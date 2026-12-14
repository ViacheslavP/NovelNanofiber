"""
Spectrum to time: the one-sided inverse Fourier transform of the response.

With the response `ψ(ω)` from [`spectrum`](@ref) the amplitude is

    ψ(t) = (1/2π) ∫ dω e^{-iωt} ψ(ω)

which for a single atom gives `ψ(t) = i e^{-γt/2} Θ(t)`: the population
`|ψ(t)|² = e^{-γt}` decays at exactly `γ_wg`, and nothing survives before the
excitation. The transform carries the `dω/2π` so this holds without a fudge
factor.

Two consequences of the finite window, both visible in the output:

* the step at `t = 0` is only half captured, `|ψ(0)|² = 1/4`;
* it also rings: on a 100-atom chain the truncation pushes a single point at
  `t ≈ 0.01` about 13% above 1, and by `t = 0.1` the trace is physical again,
  so populations with `t ≲ 0.05` are an artefact of the window.

Both come from the jump at `t = 0` and neither goes away with a finer grid — see
[`propagator_trace`](@ref), which does the transform by residues and has no
artefact at all.
"""

const WINDOWS = (:none, :tukey, :hann, :gauss)

# spectral window over [-F, F]; smoothing the spectrum is what removes the
# Gibbs overshoot of the step at t = 0
function _window(name::Symbol, ω::Float64, F::Float64)
    name === :none && return 1.0
    name === :tukey && return abs(ω) <= F / 2 ? 1.0 : 0.5 * (1 + cospi((abs(ω) - F / 2) / (F / 2)))
    name === :hann && return 0.5 * (1 + cospi(ω / F))
    name === :gauss && return exp(-2 * (ω / F)^2)
    throw(ArgumentError("unknown window $name, expected one of $WINDOWS"))
end

"""
    inverse_fourier(ψ, freqs, t; window=:none)

`ψ(t)` from `ψ(ω)`, `(dim, length(freqs))` to `(length(t), dim)`. The grid has to
be uniform: the transform is a Riemann sum over it, so a non-uniform grid
silently misweights the frequencies.

`window` multiplies the spectrum by `:hann`, `:tukey` or `:gauss` over
`[-f_max, f_max]` before the sum. The step at `t = 0` rings when the spectrum is
cut off abruptly; a smooth cutoff removes the overshoot (`:hann` and `:gauss`
take `P_max` from 1.18 to 0.99) at the cost of ~1% of the trace away from the
jump, and it does not restore the half jump at `t = 0`.
"""
function inverse_fourier(ψ::AbstractMatrix, freqs::AbstractVector, t::AbstractVector;
    window::Symbol = :none)
    size(ψ, 2) == length(freqs) ||
        throw(DimensionMismatch("$(size(ψ, 2)) columns of ψ against $(length(freqs)) frequencies"))
    length(freqs) > 1 || throw(ArgumentError("need at least two frequencies"))
    steps = diff(freqs)
    dω = (freqs[end] - freqs[1]) / (length(freqs) - 1)
    all(isapprox.(steps, dω; rtol = 1e-8, atol = 1e-12)) ||
        throw(ArgumentError("frequency grid must be uniform"))
    F = max(abs(freqs[1]), abs(freqs[end]))
    ψw = window === :none ? ψ : ψ .* transpose([_window(window, Float64(ω), F) for ω in freqs])
    phase = exp.(-im .* vec(t) .* transpose(vec(freqs)))
    (dω / (2π)) .* (phase * transpose(ψw))
end

# basis indices whose excited atom sits inside the initially excited segment:
# for `:elastic` (`dim == na`) these are `excited_atoms(ch)`; for `:raman`
# (`dim == na + 2na(na-1)`), Raman states whose excited atom `ni + 1` belongs
# to that segment are included as well.
function _excited_segment_states(ch::Chain, dim::Int)
    na = length(ch)
    seg = excited_atoms(ch)
    dim == na && return seg
    inseg = falses(na)
    inseg[seg] .= true
    idx = copy(seg)
    stride = 2 * (na - 1)
    for state in (na + 1):dim
        rel = state - na - 1
        kk = rel ÷ stride
        ni = (rel % stride) ÷ 2
        ni += (ni >= kk ? 1 : 0)
        inseg[ni + 1] && push!(idx, state)
    end
    idx
end

"""
The observables of a time-domain state `ψ(t)`, `(length(t), dim)`:

* `population` — `Σ|ψ_i(t)|²`, the excitation left in the chain;
* `initial` — `|⟨ψ₀|ψ(t)⟩|²`, the overlap with the initial state;
* `inplace` — `Σ_{excited ∈ segment}|ψ(t)|²`, the population left in the segment
  that was excited (1 at `t = 0`), i.e. the paper's "central segment"
  probability; in `:raman` this includes Raman states whose excited atom sits in
  that segment;
* `left`, `right` — `|⟨L|ψ(t)⟩|²` with the **normalised** counter-propagating
  states `L = exp(-ikz)/√n`, `R = exp(ikz)/√n` (projected onto the elastic
  subspace), so both are bounded by 1 and comparable between chain sizes. They
  are not orthogonal at half a guided wavelength (`L = ±R` there), so
  `left + right` is not a probability.
"""
function observables(ch::Chain, ψt::AbstractMatrix)
    dim = size(ψt, 2)
    ψ0 = initial_state(ch, dim)
    left = exp.(-im .* ch.k .* ch.z) ./ sqrt(length(ch))
    right = exp.(im .* ch.k .* ch.z) ./ sqrt(length(ch))
    lfull = vcat(left, zeros(ComplexF64, dim - length(left)))
    rfull = vcat(right, zeros(ComplexF64, dim - length(right)))
    seg_states = _excited_segment_states(ch, dim)
    (t = nothing,
        population = vec(sum(abs2, ψt; dims = 2)),
        initial = abs2.(ψt * conj(ψ0)),
        inplace = vec(sum(abs2, ψt[:, seg_states]; dims = 2)),
        left = abs2.(ψt * conj(lfull)),
        right = abs2.(ψt * conj(rfull)))
end

"""
    temporal_trace(chain, ψ, freqs, t; window=:none)

Time-domain observables as a named tuple of vectors over `t`:

* `population` — `Σ|ψ_i(t)|²`, the excitation left in the chain;
* `initial` — `|⟨ψ₀|ψ(t)⟩|²`, the overlap with the initial state;
* `inplace` — `Σ_{excited ∈ segment}|ψ(t)|²`, the population left in the segment
  that was excited (1 at `t = 0`), i.e. the paper's "central segment"
  probability;
* `left`, `right` — `|⟨L|ψ(t)⟩|²` for the normalised counter-propagating states
  `L = exp(-ikz)/√n`, `R = exp(ikz)/√n`.
"""
function temporal_trace(ch::Chain, ψ::AbstractMatrix, freqs::AbstractVector, t::AbstractVector;
    window::Symbol = :none)
    merge(observables(ch, inverse_fourier(ψ, freqs, t; window = window)), (t = collect(t),))
end

"""
    propagator_trace(p, mode, chain, t; basis=:elastic)

The exact time domain with no frequency grid:

    ψ(t) = i e^{-iHt} ψ₀ Θ(t),        H = (-i γ_wg/2) I + V(0)

This is the Markovian regime — the coupling is taken at resonance rather than
swept over `ω`, which is what the paper assumes when the retardation across the array
is negligible compared with the mirror response time. It costs one
eigendecomposition instead of one solve per frequency, and it has neither of the
two artefacts of the grid transform: `P(0) = 1` exactly (the excitation is
there at `t = 0`), and nothing rings.

Where the frequency dependence of `V` matters (long arrays, the non-Markovian
regime), use [`spectrum`](@ref) + [`temporal_trace`](@ref) instead.
"""
function propagator_trace(p::GreenParams, m::Mode, ch::Chain, t::AbstractVector;
    basis::Symbol = :elastic)
    dim = basisdim(ch, basis)
    γ = gamma_wg(m, p.R; γ = p.γ, λ = p.λ, full_mode = p.full_mode)
    H = Matrix{ComplexF64}(supermatrix(p, m, ch, 0.0; basis = basis))
    for i in 1:dim
        H[i, i] -= im * γ / 2
    end
    F = eigen(H)
    coeff = F.vectors \ initial_state(ch, dim)
    ψt = zeros(ComplexF64, length(t), dim)
    for (k, tk) in enumerate(t)
        tk < 0 && continue
        ψt[k, :] = im .* (F.vectors * (exp.(-im .* F.values .* tk) .* coeff))
    end
    merge(observables(ch, ψt), (t = collect(t),))
end
