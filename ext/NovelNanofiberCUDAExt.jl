module NovelNanofiberCUDAExt

using CUDA
using LinearAlgebra
using SparseArrays
using NovelNanofiber
using NovelNanofiber: AbstractBasis,
    ElasticBasis,
    GPUBackend,
    GreenParams,
    Kernel,
    Mode,
    _elastic_freq_factors,
    _tick,
    supermatrix

function _ensure_cuda()
    CUDA.functional() || error("CUDA is not functional on this host (no usable NVIDIA GPU/driver)")
    nothing
end

# Assemble a batch of `nb` elastic resolvents directly in GPU VRAM:
#   R_batch[i, j, b] = A_guided[i, j] * cis(α * ω_b * rpos[i, j]) + V_static[i, j]  (i ≠ j)
#   R_batch[i, i, b] = -ω_b - im * half_γ
function _elastic_resolvent_batch_kernel!(R_batch, A_guided, V_static, rpos, freqs, α, half_γ)
    n = size(A_guided, 1)
    nb = length(freqs)
    i = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    j = (blockIdx().y - Int32(1)) * blockDim().y + threadIdx().y
    b = blockIdx().z
    if i <= n && j <= n && b <= nb
        @inbounds begin
            ω = freqs[b]
            if i == j
                R_batch[i, j, b] = ComplexF64(-ω, -half_γ)
            else
                R_batch[i, j, b] = A_guided[i, j] * cis(α * ω * rpos[i, j]) + V_static[i, j]
            end
        end
    end
    return nothing
end

# Apply LAPACK/cuBLAS row pivots `pivots[1:n, b]` to `B[1:n, 1, b]` in-place on GPU.
function _apply_pivots_batch_kernel!(B_batch, pivots)
    b = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    nb = size(B_batch, 3)
    n = size(B_batch, 1)
    if b <= nb
        @inbounds for i in 1:n
            p = Int(pivots[i, b])
            if p != i
                tmp = B_batch[i, 1, b]
                B_batch[i, 1, b] = B_batch[p, 1, b]
                B_batch[p, 1, b] = tmp
            end
        end
    end
    return nothing
end

# Fill phase[j, k] = exp(-im * t[j] * freqs[k]) directly on the GPU.
function _fourier_phase_kernel!(phase, t, freqs)
    nt = length(t)
    nf = length(freqs)
    j = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    k = (blockIdx().y - Int32(1)) * blockDim().y + threadIdx().y
    if j <= nt && k <= nf
        @inbounds phase[j, k] = cis(-t[j] * freqs[k])
    end
    return nothing
end

# Pure batched cuBLAS solve for all `n`:
#   1. `getrf_strided_batched!` computes P A = L U for all `nb` systems in one call
#   2. `_apply_pivots_batch_kernel!` applies row permutations P to B in VRAM
#   3. Two `trsm_batched!` calls solve L y = P B and U x = y in parallel
# (Avoids `cublasZgetrsBatched`, which segfaults in cuBLAS 13.4 for n >= 100.)
function _solve_batch_gpu!(R_batch::CuArray{ComplexF64, 3}, B_batch::CuArray{ComplexF64, 3})
    nb = size(R_batch, 3)
    if isdefined(CUDA.CUBLAS, :getrf_strided_batched!) &&
       isdefined(CUDA.CUBLAS, :trsm_batched!)
        pivots, info_rf, _ = CUDA.CUBLAS.getrf_strided_batched!(R_batch, true)
        any(!iszero, Array(info_rf)) && error("batched GPU LU factorization failed (singular resolvent)")
        @cuda threads = min(nb, 256) blocks = cld(nb, 256) _apply_pivots_batch_kernel!(B_batch, pivots)
        R_views = [view(R_batch, :, :, b) for b in 1:nb]
        B_views = [view(B_batch, :, :, b) for b in 1:nb]
        CUDA.CUBLAS.trsm_batched!('L', 'L', 'N', 'U', one(ComplexF64), R_views, B_views)
        CUDA.CUBLAS.trsm_batched!('L', 'U', 'N', 'N', one(ComplexF64), R_views, B_views)
    else
        for b in 1:nb
            ldiv!(lu!(view(R_batch, :, :, b)), view(B_batch, :, 1, b))
        end
    end
    B_batch
end

function NovelNanofiber.solve_linear(::GPUBackend, R::AbstractMatrix, ψ0::AbstractVector)
    _ensure_cuda()
    d_ψ0 = CuVector{ComplexF64}(ψ0)
    if R isa SparseMatrixCSC
        d_R = CUDA.CUSPARSE.CuSparseMatrixCSR(ComplexF64.(R))
        d_x = CUDA.zeros(ComplexF64, length(ψ0))
        CUDA.CUSOLVER.csrlsvqr!(d_R, d_ψ0, d_x, 1e-12, Cint(0), 'O')
        return Array(d_x)
    end
    d_R = CuMatrix{ComplexF64}(R)
    Array(ldiv!(lu!(d_R), copy(d_ψ0)))
end

function NovelNanofiber.solve_spectrum(backend::GPUBackend, k::Kernel, p::GreenParams, m::Mode,
    ::ElasticBasis, ψ0::Vector{ComplexF64}, γ::Float64, freqs::AbstractVector;
    progress::Bool = true)
    _ensure_cuda()
    n = length(ψ0)
    nf = length(freqs)
    out = Matrix{ComplexF64}(undef, n, nf)
    nf == 0 && return out

    factors = _elastic_freq_factors(k, p, m)
    d_A = CuMatrix{ComplexF64}(factors.A_guided)
    d_S = CuMatrix{ComplexF64}(factors.V_static)
    d_rpos = CuMatrix{Float64}(k.rpos)
    d_ψ0 = CuVector{ComplexF64}(ψ0)
    half_γ = γ / 2

    bs_max = min(backend.batch_size, nf)
    R_pool = CuArray{ComplexF64}(undef, n, n, bs_max)
    B_pool = CuArray{ComplexF64}(undef, n, 1, bs_max)
    threads = (16, 16)

    done = 0
    for start in 1:bs_max:nf
        stop = min(start + bs_max - 1, nf)
        nb = stop - start + 1
        d_freqs = CuVector{Float64}(Float64.(freqs[start:stop]))
        # Keep concrete CuArray for batched cuBLAS pointer extraction on tail batch
        R_sub = nb == bs_max ? R_pool : CuArray{ComplexF64}(undef, n, n, nb)
        B_sub = nb == bs_max ? B_pool : CuArray{ComplexF64}(undef, n, 1, nb)

        blocks = (cld(n, threads[1]), cld(n, threads[2]), nb)
        @cuda threads = threads blocks = blocks _elastic_resolvent_batch_kernel!(
            R_sub, d_A, d_S, d_rpos, d_freqs, factors.α, half_γ)
        B_sub .= reshape(d_ψ0, n, 1, 1)
        _solve_batch_gpu!(R_sub, B_sub)
        out[:, start:stop] = reshape(Array(B_sub), n, nb)

        done = stop
        progress && nf > 1 && _tick(done, nf)
    end
    progress && _tick(nf, nf)
    out
end

function NovelNanofiber.solve_spectrum(backend::GPUBackend, k::Kernel, p::GreenParams, m::Mode,
    b::AbstractBasis, ψ0::Vector{ComplexF64}, γ::Float64, freqs::AbstractVector;
    progress::Bool = true)
    _ensure_cuda()
    dim = length(ψ0)
    nf = length(freqs)
    out = Matrix{ComplexF64}(undef, dim, nf)
    for (idx, ω) in enumerate(freqs)
        V = supermatrix(k, p, m, ω, b)
        R = V - (ω + im * γ / 2) * I
        out[:, idx] = NovelNanofiber.solve_linear(backend, R, ψ0)
        progress && nf > 1 && idx % max(1, nf ÷ 20) == 0 && _tick(idx, nf)
    end
    progress && _tick(nf, nf)
    out
end

function NovelNanofiber.fourier_matmul(::GPUBackend, t::AbstractVector, freqs::AbstractVector,
    ψw::AbstractMatrix, dω::Real)
    _ensure_cuda()
    nt = length(t)
    nf = length(freqs)
    d_t = CuVector{Float64}(Float64.(vec(t)))
    d_f = CuVector{Float64}(Float64.(vec(freqs)))
    d_phase = CuMatrix{ComplexF64}(undef, nt, nf)
    threads = (16, 16)
    blocks = (cld(nt, threads[1]), cld(nf, threads[2]))
    @cuda threads = threads blocks = blocks _fourier_phase_kernel!(d_phase, d_t, d_f)
    d_ψw = CuMatrix{ComplexF64}(ComplexF64.(ψw))
    Array((dω / (2π)) .* (d_phase * transpose(d_ψw)))
end

end
