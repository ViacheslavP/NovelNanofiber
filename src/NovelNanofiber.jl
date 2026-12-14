"""
Atom chains near a nanofiber: collective decay, Dyson resummation of the
guided-mode interaction, and the spectrum-to-time map.

Units: ħ = c = 1, frequencies in units of the atomic frequency ω₀ = 1,
lengths in reduced wavelengths λ̄, time in 1/ω₀. The vacuum decay rate of the
excited level is γ = 1; the rate including the guided mode is [`gamma_wg`](@ref)
and is slightly larger.

The resolvent follows the Dyson form

    ψ(ω) = (ω₀ - ω - i γ_wg/2 - Σ(ω))⁻¹ ψ₀

with `Σ` carrying only the inter-atomic coupling: a single atom's own decay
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
include("mode.jl")
include("green.jl")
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
    Mode,
    guided_mode,
    gamma_wg,
    field,
    guided_half_wavelength,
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
