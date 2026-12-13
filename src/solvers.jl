"""
The resolvent and the frequency sweep.

For a chain of `n` atoms, `ψ(ω) = R(ω)⁻¹ ψ₀` with

    R(ω) = (ω₀ - ω - i γ_wg/2) I + V(ω)

`V` carries the inter-atomic coupling only; the single-atom rate `γ_wg` is a
scalar on the diagonal. The pole of one atom therefore sits at
`ω₀ - i γ_wg/2` and its linewidth is `γ_wg`, which is what the tests pin.
"""

"""
    resolvent(p, mode, chain, ω; extended=false, ω0=1.0)

The `dim × dim` resolvent matrix at frequency `ω`.
"""
function resolvent(p::GreenParams, m::Mode, ch::Chain, ω::Real;
    extended::Bool = false, ω0::Real = 1.0)
    V = supermatrix(p, m, ch, ω; extended = extended)
    shift = ω0 - ω - im * gamma_wg(m, p.R; γ = p.γ, paraxial = p.paraxial) / 2
    V + shift * I
end

basis_dim(ch::Chain, extended::Bool) = extended ? length(ch) + 2 * length(ch) * (length(ch) - 1) : length(ch)

function initial_state(ch::Chain, dim::Int)
    dim >= length(ch) || throw(ArgumentError("basis is smaller than the chain"))
    vcat(ch.c, zeros(ComplexF64, dim - length(ch)))
end

"""
    spectrum(p, mode, chain, freqs; extended=false, ω0=1.0, progress=true)

Solve the Dyson equation on the frequency grid `freqs` and return the
`(dim, length(freqs))` array of `ψ(ω)`. The chain's frequency-independent
kernel is built once and reused for every frequency.
"""
function spectrum(p::GreenParams, m::Mode, ch::Chain, freqs::AbstractVector;
    extended::Bool = false, ω0::Real = 1.0, progress::Bool = true)
    extended && length(ch) < 2 &&
        throw(ArgumentError("the extended basis needs at least two atoms"))
    dim = basis_dim(ch, extended)
    ψ0 = initial_state(ch, dim)
    γ = gamma_wg(m, p.R; γ = p.γ, paraxial = p.paraxial)
    k = kernel(p, m, ch)
    out = Matrix{ComplexF64}(undef, dim, length(freqs))
    nf = length(freqs)
    for (idx, ω) in enumerate(freqs)
        σ = _sigma(k, p, m, Float64(ω))
        V = extended ? _extended_matrix(σ, length(ch)) : _elastic_matrix(σ, length(ch))
        R = V + (ω0 - ω - im * γ / 2) * I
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
