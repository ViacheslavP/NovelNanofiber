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

# cuBLAS `getrsBatched` is fastest for small/medium chains (`n <= 64`), while
# cuSOLVER `lu!`/`ldiv!` avoids cuBLAS 13.x `cublasZgetrsBatched` crashes at
# larger `n` and excels on large dense matrices.
const _CUBLAS_BATCHED_MAX_N = 64

function _solve_batch_gpu!(R_batch::CuArray{ComplexF64, 3}, B_batch::CuArray{ComplexF64, 3})
    n = size(R_batch, 1)
    if n <= _CUBLAS_BATCHED_MAX_N &&
       isdefined(CUDA.CUBLAS, :getrf_strided_batched!) &&
       isdefined(CUDA.CUBLAS, :getrs_strided_batched!)
        pivots, info_rf, _ = CUDA.CUBLAS.getrf_strided_batched!(R_batch, true)
        any(!iszero, Array(info_rf)) && error("batched GPU LU factorization failed (singular resolvent)")
        info_rs, _ = CUDA.CUBLAS.getrs_strided_batched!('N', R_batch, B_batch, pivots)
        info_rs[] == 0 || error("batched GPU triangular solve failed (info = $(info_rs[]))")
    else
        for b in 1:size(R_batch, 3)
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
