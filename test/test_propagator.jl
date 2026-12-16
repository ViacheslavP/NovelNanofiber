@testset "propagator: no grid, no artefacts" begin
    m = guided_mode()
    d = guided_half_wavelength(m)
    p = default_params()
    γ = gamma_wg(m, p.R)
    t = range(-0.5, 3.0; length = 141)
    i0 = argmin(abs.(t))

    single = excited_chain(1, d; k = m.k)
    pr = propagator_trace(p, m, single, t)
    @test pr.population[1] == 0                     # nothing before the excitation
    @test pr.population[i0] ≈ 1.0                   # the excitation is there at t = 0
    for i in eachindex(t)
        t[i] < 0 && continue
        @test pr.population[i] ≈ exp(-γ * t[i]) rtol = 1e-10
    end
    @test maximum(pr.population) ≈ 1.0 rtol = 1e-12 # no Gibbs overshoot

    chain3 = excited_chain(3, d; k = m.k)
    pr3 = propagator_trace(p, m, chain3, t)
    freqs = range(-200, 200; length = 4001)
    g3 = temporal_trace(chain3, spectrum(p, m, chain3, freqs; progress = false), freqs, t)

    # away from t = 0 the two methods describe the same decay
    win = t .> 0.3
    @test maximum(abs.(pr3.population[win] .- g3.population[win])) < 2e-2
    @test maximum(pr3.population) ≈ 1.0 rtol = 1e-10
    @test g3.population[i0] ≈ 0.25 rtol = 5e-2      # the grid transform halves the jump

    # the Raman basis works through the same path (both Symbol and AbstractBasis)
    prr = propagator_trace(p, m, chain3, t; basis = :raman)
    prr_t = propagator_trace(p, m, chain3, t; basis = RamanBasis())
    @test prr_t.population ≈ prr.population rtol = 1e-12
    @test length(prr.population) == length(t)
    @test maximum(prr.population) ≈ 1.0 rtol = 1e-10
    @test maximum(abs.(prr.population[win] .- pr3.population[win])) < 1e-3
    @test_throws DimensionMismatch observables(chain3, zeros(ComplexF64, 2, 7))

    # `inplace` is the population of the initially excited segment: 1 at t = 0,
    # and equals total population on a bare Dicke chain even in `:raman`
    @test pr3.inplace[i0] ≈ 1.0 rtol = 1e-10
    @test pr3.inplace[i0] > pr3.population[i0] * 0.5
    @test pr3.inplace[end] < 0.1 && pr3.inplace[end] < pr3.inplace[i0]
    @test prr.inplace ≈ prr.population rtol = 1e-12

    coll2 = scenarios(; n = 2, mode = m)[2].chain
    prc = propagator_trace(p, m, coll2, t; basis = :raman)
    @test prc.inplace[i0] ≈ 1.0 rtol = 1e-10
    @test all(prc.inplace .<= prc.population .+ 1e-12)

    # pulses are overlaps with unit vectors, so they stay below 1
    @test maximum(pr3.left) <= 1 + 1e-12
    @test maximum(pr3.right) <= 1 + 1e-12
    @test maximum(g3.left) <= 1 + 1e-12
    @test maximum(g3.right) <= 1 + 1e-12
end
