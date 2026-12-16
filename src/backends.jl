"""
Execution backend abstractions for linear solves and spectrum transforms.

Subtypes of [`AbstractBackend`](@ref) implement:

* `solve_linear(backend, R, ψ0)` — solve `R \\ ψ0` for a single resolvent;
* `solve_spectrum(backend, k, p, m, basis, ψ0, γ, freqs; progress)` — sweep the
  Dyson equation over `freqs`;
* `fourier_matmul(backend, t, freqs, ψw, dω)` — evaluate `(dω/2π) exp(-i t ωᵀ) ψwᵀ`.

Built-in backends are [`CPUBackend`](@ref) (default) and [`GPUBackend`](@ref),
which is activated by the `NovelNanofiberCUDAExt` package extension once
`using CUDA` is loaded.
"""
abstract type AbstractBackend end

"""
    CPUBackend()

Default CPU execution backend using standard `LinearAlgebra` / `SuiteSparse`
solvers.
"""
struct CPUBackend <: AbstractBackend end

"""
    GPUBackend(; batch_size=64)

NVIDIA GPU execution backend backed by `CUDA.jl` (loaded on demand via the
`NovelNanofiberCUDAExt` package extension).

For `:elastic` frequency sweeps, `batch_size` controls how many frequencies are
assembled via a CUDA kernel and inverted simultaneously in VRAM via batched
cuBLAS LU factorization.
"""
struct GPUBackend <: AbstractBackend
    batch_size::Int

    function GPUBackend(; batch_size::Int = 64)
        batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
        new(batch_size)
    end
end

_backend_unavailable(b::GPUBackend) =
    throw(ArgumentError("GPUBackend requires CUDA.jl; install CUDA.jl and run `using CUDA` before passing GPUBackend()"))
_backend_unavailable(b::AbstractBackend) =
    throw(ArgumentError("no solver implementation registered for backend $(typeof(b))"))

# Precompute the frequency-independent parts of the `:elastic` resolvent so a
# frequency sweep (on CPU or in a CUDA kernel) evaluates only a scalar `cis` per
# off-diagonal entry:
#   R(ω)[i, j] = A_guided[i, j] * cis(α * ω * rpos[i, j]) + V_static[i, j]   (i ≠ j)
#   R(ω)[i, i] = -ω - im * γ / 2
function _elastic_freq_factors(k::Kernel, p::GreenParams, m::Mode)
    n = length(k.z)
    A_guided = zeros(ComplexF64, n, n)
    V_static = zeros(ComplexF64, n, n)
    DzSub = _sub_propagator(p, k)
    pref = (2im * π / m.vg) * k.d2
    for j in 1:n, i in 1:n
        i == j && continue
        ahead = k.z[i] < k.z[j]
        T33 = ahead ? k.forward[3, 3] : k.backward[3, 3]
        S33 = ahead ? k.forward_sub[3, 3] : k.backward_sub[3, 3]
        A_guided[i, j] = T33 * pref * cis(k.rpos[i, j])
        v = -S33 * DzSub[i, j] * k.d2
        if p.radiation
            v += k.d2 * k.D1[i, j]
        end
        V_static[i, j] = v
    end
    α = (m.vp / m.vg) * EPS_RATIO
    (A_guided = A_guided, V_static = V_static, α = α)
end

solve_linear(::CPUBackend, R, ψ0::AbstractVector) = R \ ψ0
solve_linear(b::AbstractBackend, R, ψ0::AbstractVector) = _backend_unavailable(b)

function solve_spectrum(backend::CPUBackend, k::Kernel, p::GreenParams, m::Mode,
    b::AbstractBasis, ψ0::Vector{ComplexF64}, γ::Float64, freqs::AbstractVector;
    progress::Bool = true)
    dim = length(ψ0)
    nf = length(freqs)
    out = Matrix{ComplexF64}(undef, dim, nf)
    for (idx, ω) in enumerate(freqs)
        V = supermatrix(k, p, m, ω, b)
        R = V - (ω + im * γ / 2) * I
        out[:, idx] = solve_linear(backend, R, ψ0)
        progress && nf > 1 && idx % max(1, nf ÷ 20) == 0 && _tick(idx, nf)
    end
    progress && _tick(nf, nf)
    out
end

function solve_spectrum(backend::AbstractBackend, k::Kernel, p::GreenParams, m::Mode,
    b::AbstractBasis, ψ0::Vector{ComplexF64}, γ::Float64, freqs::AbstractVector;
    progress::Bool = true)
    _backend_unavailable(backend)
end

function fourier_matmul(::CPUBackend, t::AbstractVector, freqs::AbstractVector,
    ψw::AbstractMatrix, dω::Real)
    phase = exp.(-im .* vec(t) .* transpose(vec(freqs)))
    (dω / (2π)) .* (phase * transpose(ψw))
end

function fourier_matmul(backend::AbstractBackend, t::AbstractVector, freqs::AbstractVector,
    ψw::AbstractMatrix, dω::Real)
    _backend_unavailable(backend)
end
