"""
Atom chains near a nanofiber: collective decay, Dyson resummation of the
guided-mode interaction, and the spectrum-to-time map.

Units: ħ = c = 1, lengths in the free-space reduced wavelength λ̄ = λ₀/2π,
time in 1/γ (vacuum decay rate γ = 1). In [`guided_mode`](@ref), `ω` is the
carrier optical frequency in units of ω₀ = 1; in [`resolvent`](@ref) and
[`spectrum`](@ref), `ω` is the detuning from atomic resonance in units of `γ`
(zero is resonance). The single-atom decay rate including the guided mode is
[`gamma_wg`](@ref) and is slightly larger than `γ`.

The resolvent follows the Dyson form

    ψ(ω) = ((-ω - i γ_wg/2) I + V(ω))⁻¹ ψ₀

with `V` carrying only the inter-atomic coupling: a single atom's own decay
lives in `γ_wg/2` and nowhere else, so the two are never counted twice.
"""
module NovelNanofiber

using Dates
using ForwardDiff
using DelimitedFiles
using LinearAlgebra
using Printf
using QuadGK: quadgk
using Random
using SparseArrays
using SpecialFunctions: besselj, besselk

include("chains.jl")
include("bases.jl")
include("mode.jl")
include("green.jl")
include("backends.jl")
include("solvers.jl")
include("temporal.jl")
include("scenarios.jl")
include("journal.jl")

export Chain,
    chain,
    excited_chain,
    ground_chain,
    join_chains,
    excited_atoms,
    AbstractBasis,
    ElasticBasis,
    RamanBasis,
    AbstractBackend,
    CPUBackend,
    CUDABackend,
    Mode,
    guided_mode,
    gamma_wg,
    field,
    guided_half_wavelength,
    guided_wavelength,
    GreenParams,
    default_params,
    sigma_blocks,
    supermatrix,
    basisdim,
    spectrum,
    resolvent,
    inverse_fourier,
    temporal_trace,
    propagator_trace,
    observables,
    Scenario,
    scenarios,
    run_scenario,
    write_journal,
    write_meta,
    run_metadata

end
