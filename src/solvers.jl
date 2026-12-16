"""
The resolvent and the frequency sweep.

For a chain of `n` atoms, `ψ(ω) = R(ω)⁻¹ ψ₀` at detuning `ω` with

    R(ω) = (-ω - i γ_wg/2) I + V(ω)

`V` carries the inter-atomic coupling only; the single-atom rate `γ_wg` is a
scalar on the diagonal. The pole of one atom therefore sits at `-i γ_wg/2`
(resonance at `ω = 0`) and its linewidth is `γ_wg`, which is what the tests pin.
"""

"""
    resolvent(p, mode, chain, ω; basis=:elastic)

The `dim × dim` resolvent matrix at detuning `ω`. Zero frequency is the atomic
resonance, Lamb shift included; the shift itself is not computed here, so no
extra term appears in the denominator.
"""
function resolvent(p::GreenParams, m::Mode, ch::Chain, ω::Real;
    basis::Union{Symbol, AbstractBasis} = :elastic)
    V = supermatrix(p, m, ch, ω; basis = basis)
    V - (ω + im * gamma_wg(m, p.R; γ = p.γ, λ = p.λ, full_mode = p.full_mode) / 2) * I
end

"""
    spectrum(p, mode, chain, freqs; basis=:elastic, backend=CPUBackend(), progress=true)

Solve the Dyson equation on the detuning grid `freqs` and return the
`(dim, length(freqs))` array of `ψ(ω)`. The chain's frequency-independent
kernel is built once and reused for every frequency. Pass `backend = CUDABackend()`
(after `using CUDA`) to assemble and invert resolvent batches on an NVIDIA GPU.
"""
function spectrum(p::GreenParams, m::Mode, ch::Chain, freqs::AbstractVector;
    basis::Union{Symbol, AbstractBasis} = :elastic,
    backend::AbstractBackend = CPUBackend(), progress::Bool = true)
    b = resolve_basis(basis)
    dim = basisdim(ch, b)
    ψ0 = initial_state(ch, dim)
    γ = gamma_wg(m, p.R; γ = p.γ, λ = p.λ, full_mode = p.full_mode)
    k = kernel(p, m, ch)
    solve_spectrum(backend, k, p, m, b, ψ0, γ, freqs; progress = progress)
end

function _tick(i::Int, n::Int)
    print(stderr, @sprintf("\r%3d%%", round(Int, 100i / n)))
    i == n && print(stderr, "\r")
    flush(stderr)
    nothing
end
