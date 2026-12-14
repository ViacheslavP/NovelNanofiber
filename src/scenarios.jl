"""
The configurations from the 2020 calculation, as data.

Each scenario is the chain a figure was computed for: an excited block of atoms
plus mirrors (chains with no excitation) or absorbers (randomly placed atoms
with no excitation), separated by half or quarter wavelengths.
"""
struct Scenario
    name::String
    chain::Chain
end

Base.length(sc::Scenario) = length(sc.chain)

# gaps between the blocks, in λ̄ — the two the original used
const HALF_GAP = 0.5
const QUARTER_GAP = 0.25

"""
    scenarios(; n=100, d=0.5, seed=1)

The six chains of the original run: a bare Dicke chain, a chain with one
collective state, one and two defects, and absorption from one side and from
the environment. `n` is the block size, `d` the intra-block spacing (λ̄).
"""
function scenarios(; n::Integer = 100, d::Real = 0.5, seed::Integer = 1)
    rng = MersenneTwister(seed)
    excited = excited_chain(n, d)
    mirror = ground_chain(n, d)
    absorber = ground_chain(n, d; random = true, rng = rng)
    [
        Scenario("dicke", excited),
        Scenario("collective",
            join_chains(mirror, join_chains(excited, mirror; gap = HALF_GAP); gap = HALF_GAP)),
        Scenario("single_defect",
            join_chains(excited, join_chains(mirror, mirror; gap = HALF_GAP); gap = QUARTER_GAP)),
        Scenario("two_defects",
            join_chains(mirror, join_chains(excited, mirror; gap = QUARTER_GAP); gap = QUARTER_GAP)),
        Scenario("absorb_one_side",
            join_chains(excited, join_chains(absorber, absorber; gap = HALF_GAP); gap = HALF_GAP)),
        Scenario("absorb_env",
            join_chains(absorber, join_chains(excited, absorber; gap = HALF_GAP); gap = HALF_GAP)),
    ]
end

"""
    run_scenario(p, mode, scenario; t, nof, f_max, basis=:elastic, ω0=1, progress=true, window=:none)

Sweep the spectrum and map it to time, returning the trace from
[`temporal_trace`](@ref). `window` smooths the spectrum before the transform —
see [`inverse_fourier`](@ref).
"""
function run_scenario(p::GreenParams, m::Mode, sc::Scenario;
    t::AbstractVector, nof::Integer, f_max::Real,
    basis::Symbol = :elastic, ω0::Real = 1.0, progress::Bool = true,
    window::Symbol = :none)
    freqs = range(-f_max, f_max; length = nof)
    ψ = spectrum(p, m, sc.chain, freqs; basis = basis, ω0 = ω0, progress = progress)
    temporal_trace(sc.chain, ψ, freqs, t; window = window)
end
