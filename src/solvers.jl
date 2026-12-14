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
function resolvent(p::GreenParams, m::Mode, ch::Chain, ω::Real; basis::Symbol = :elastic)
    V = supermatrix(p, m, ch, ω; basis = basis)
    V - (ω + im * gamma_wg(m, p.R; γ = p.γ, λ = p.λ, full_mode = p.full_mode) / 2) * I
end

"""
    basisdim(chain, basis)

`n` for `:elastic`, `n + 2n(n-1)` for `:raman`.
"""
function basisdim(ch::Chain, basis::Symbol)
    n = length(ch)
    basis === :elastic && return n
    basis === :raman && return n < 2 ? throw(ArgumentError("the Raman basis needs at least two atoms")) :
           n + 2 * n * (n - 1)
    throw(ArgumentError("unknown basis $basis, expected :elastic or :raman"))
end

function initial_state(ch::Chain, dim::Int)
    dim >= length(ch) || throw(ArgumentError("basis is smaller than the chain"))
    vcat(ch.c, zeros(ComplexF64, dim - length(ch)))
end

"""
    spectrum(p, mode, chain, freqs; basis=:elastic, progress=true)

Solve the Dyson equation on the detuning grid `freqs` and return the
`(dim, length(freqs))` array of `ψ(ω)`. The chain's frequency-independent
kernel is built once and reused for every frequency.
"""
function spectrum(p::GreenParams, m::Mode, ch::Chain, freqs::AbstractVector;
    basis::Symbol = :elastic, progress::Bool = true)
    dim = basisdim(ch, basis)
    ψ0 = initial_state(ch, dim)
    γ = gamma_wg(m, p.R; γ = p.γ, λ = p.λ, full_mode = p.full_mode)
    k = kernel(p, m, ch)
    out = Matrix{ComplexF64}(undef, dim, length(freqs))
    nf = length(freqs)
    for (idx, ω) in enumerate(freqs)
        σ = _sigma(k, p, m, Float64(ω))
        V = basis === :elastic ? _elastic_matrix(σ, length(ch)) : _raman_matrix(σ, length(ch))
        R = V - (ω + im * γ / 2) * I
        out[:, idx] = R \ ψ0
        progress && nf > 1 && idx % max(1, nf ÷ 20) == 0 && _tick(idx, nf)
    end
    progress && _tick(nf, nf)
    out
end

function _tick(i::Int, n::Int)
    print(stderr, @sprintf("\r%3d%%", round(Int, 100i / n)))
    i == n && print(stderr, "\r")
    flush(stderr)
    nothing
end
