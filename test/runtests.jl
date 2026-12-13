using NovelNanofiber
using NovelNanofiber: TRACE_COLUMNS, field
using LinearAlgebra
using QuadGK: quadgk
using Random
using SparseArrays
using Test

# Reference values from the 2020 Python run (sympy solve of the characteristic
# equation at ω = 1, n = 1.45, a = 2π·200/780), used as anchors for the port.
const REF_K = 1.0951842440279334
const REF_VG = 0.7019016375228685
const REF_E = -0.10061566963446192im
const REF_DE = 0.02213673560986886im
const REF_EZ = 0.0431347854302855
const REF_GAMMA_WG = 1.0449775386883493
const REF_SIGMA_12 = 0.02375222023055881im

@testset "NovelNanofiber" begin
    include("test_chains.jl")
    include("test_mode.jl")
    include("test_green.jl")
    include("test_solvers.jl")
    include("test_temporal.jl")
    include("test_scenarios.jl")
end
