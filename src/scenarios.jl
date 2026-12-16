"""
The configurations from the 2020 calculation, as data.

Each scenario is the chain a figure was computed for: an excited block of atoms
plus mirrors (chains with no excitation) or absorbers (randomly placed atoms
with no excitation), separated by half or a quarter of the guided wavelength.
"""
struct Scenario
    name::String
    chain::Chain
end

Base.length(sc::Scenario) = length(sc.chain)

"""
    scenarios(; n=100, d=nothing, seed=1, mode=guided_mode())

The six chains of the original run: a bare Dicke chain, a chain with one
collective state, one and two defects, and absorption from one side and from
the environment. `n` is the block size, `d` the intra-block spacing (λ̄) — by
default half the guided wavelength, `π/k`, which is the Bragg condition. The
gaps between the blocks are `d` and `d/2`, i.e. half and a quarter of the guided
wavelength, so every block stays on the same lattice.
"""
function scenarios(; n::Integer = 100, d::Union{Nothing, Real} = nothing,
    seed::Integer = 1, mode::Mode = guided_mode())
    d = d === nothing ? guided_half_wavelength(mode) : Float64(d)
    k = mode.k
    half_gap, quarter_gap = d, d / 2
    rng = MersenneTwister(seed)
    excited = excited_chain(n, d; k = k)
    mirror = ground_chain(n, d; k = k)
    absorber = ground_chain(n, d; k = k, random = true, rng = rng)
    [
        Scenario("dicke", excited),
        Scenario("collective",
            join_chains(mirror, join_chains(excited, mirror; gap = half_gap); gap = half_gap)),
        Scenario("single_defect",
            join_chains(excited, join_chains(mirror, mirror; gap = half_gap); gap = quarter_gap)),
        Scenario("two_defects",
            join_chains(mirror, join_chains(excited, mirror; gap = quarter_gap); gap = quarter_gap)),
        Scenario("absorb_one_side",
            join_chains(excited, join_chains(absorber, absorber; gap = half_gap); gap = half_gap)),
        Scenario("absorb_env",
            join_chains(absorber, join_chains(excited, absorber; gap = half_gap); gap = half_gap)),
    ]
end

"""
    run_scenario(p, mode, scenario; t, nof, f_max, basis=:elastic, progress=true, window=:none)

Sweep the spectrum and map it to time, returning the trace from
[`temporal_trace`](@ref). `window` smooths the spectrum before the transform —
see [`inverse_fourier`](@ref).
"""
function run_scenario(p::GreenParams, m::Mode, sc::Scenario;
    t::AbstractVector, nof::Integer, f_max::Real,
    basis::Union{Symbol, AbstractBasis} = :elastic,
    backend::AbstractBackend = CPUBackend(), progress::Bool = true,
    window::Symbol = :none)
    freqs = range(-f_max, f_max; length = nof)
    ψ = spectrum(p, m, sc.chain, freqs; basis = basis, backend = backend, progress = progress)
    temporal_trace(sc.chain, ψ, freqs, t; window = window, backend = backend)
end
