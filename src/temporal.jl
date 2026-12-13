"""
Spectrum to time: the one-sided inverse Fourier transform of the response.

With the response `ψ(ω)` from [`spectrum`](@ref) the amplitude is

    ψ(t) = (1/2π) ∫ dω e^{-iωt} ψ(ω)

which for a single atom gives `ψ(t) = i e^{-iω₀t - γt/2} Θ(t)`: the population
`|ψ(t)|² = e^{-γt}` decays at exactly `γ_wg`, and nothing survives before the
excitation. The transform carries the `dω/2π` so this holds without a fudge
factor.

Two consequences of the finite window, both visible in the output:

* the step at `t = 0` is only half captured, `|ψ(0)|² = 1/4`;
* it also rings: on a 100-atom chain the truncation pushes a single point at
  `t ≈ 0.01` about 13% above 1, and by `t = 0.1` the trace is physical again,
  so populations with `t ≲ 0.05` are an artefact of the window.
"""

"""
    inverse_fourier(ψ, freqs, t)

`ψ(t)` from `ψ(ω)`, `(dim, length(freqs))` to `(length(t), dim)`. The grid has to
be uniform: the transform is a Riemann sum over it, so a non-uniform grid
silently misweights the frequencies.
"""
function inverse_fourier(ψ::AbstractMatrix, freqs::AbstractVector, t::AbstractVector)
    size(ψ, 2) == length(freqs) ||
        throw(DimensionMismatch("$(size(ψ, 2)) columns of ψ against $(length(freqs)) frequencies"))
    length(freqs) > 1 || throw(ArgumentError("need at least two frequencies"))
    steps = diff(freqs)
    dω = (freqs[end] - freqs[1]) / (length(freqs) - 1)
    all(isapprox.(steps, dω; rtol = 1e-8, atol = 1e-12)) ||
        throw(ArgumentError("frequency grid must be uniform"))
    phase = exp.(-im .* vec(t) .* transpose(vec(freqs)))
    (dω / (2π)) .* (phase * transpose(ψ))
end

"""
    temporal_trace(chain, ψ, freqs, t)

Time-domain observables as a named tuple of vectors over `t`:

* `population` — `Σ|ψ_i(t)|²`, the excitation left in the chain;
* `initial` — `|⟨ψ₀|ψ(t)⟩|²`, the overlap with the initial state;
* `inplace` — `Σ|c_i|²|ψ_i(t)|²`, the part that never left its atom;
* `left`, `right` — `|⟨L|ψ(t)⟩|²` for the two counter-propagating states
  `L = exp(-2πi z)`, `R = exp(2πi z)`.
"""
function temporal_trace(ch::Chain, ψ::AbstractMatrix, freqs::AbstractVector, t::AbstractVector)
    ψt = inverse_fourier(ψ, freqs, t)
    dim = size(ψt, 2)
    ψ0 = initial_state(ch, dim)
    left = exp.(-2π * im .* ch.z)
    right = exp.(2π * im .* ch.z)
    lfull = vcat(left, zeros(ComplexF64, dim - length(left)))
    rfull = vcat(right, zeros(ComplexF64, dim - length(right)))
    (t = collect(t),
        population = vec(sum(abs2, ψt; dims = 2)),
        initial = abs2.(ψt * conj(ψ0)),
        inplace = vec(sum(abs2, ψt .* transpose(ψ0); dims = 2)),
        left = abs2.(ψt * conj(lfull)),
        right = abs2.(ψt * conj(rfull)))
end
