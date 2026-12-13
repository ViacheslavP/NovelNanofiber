@testset "spectrum to time" begin
    m = guided_mode()
    p = default_params()
    γ = gamma_wg(m, p.R)
    ch = excited_chain(1, 0.5)

    freqs = range(-400, 400; length = 20001)
    ψ = spectrum(p, m, ch, freqs; progress = false)
    t = [0.0, 0.5, 1.0, 2.0, 3.0]
    tr = temporal_trace(ch, ψ, freqs, t)

    # the transform carries dω/2π, so a single atom decays as e^{-γt}
    @test tr.population[1] ≈ 0.25 rtol = 2e-2          # half jump right at t = 0
    for i in 2:length(t)
        @test tr.population[i] ≈ exp(-γ * t[i]) rtol = 5e-3
    end
    # one basis state: the initial overlap is the population itself
    @test tr.initial ≈ tr.population rtol = 1e-10
    @test tr.inplace ≈ tr.population rtol = 1e-10

    # the fitted rate is γ_wg, which is what the old constant 0.5 got wrong
    fitted = -(log(tr.population[end]) - log(tr.population[2])) / (t[end] - t[2])
    @test fitted ≈ γ rtol = 5e-3

    @test_throws DimensionMismatch inverse_fourier(ψ, freqs[1:10], t)
    skewed = collect(freqs)
    skewed[5000] += 1e-3
    @test_throws ArgumentError inverse_fourier(ψ, skewed, t)

    # a chain: away from the jump at t = 0 the population is a probability
    chain3 = excited_chain(3, 0.5)
    grid = range(-200, 200; length = 4001)
    ψ3 = spectrum(p, m, chain3, grid; progress = false)
    tr3 = temporal_trace(chain3, ψ3, grid, range(0.0, 8.0; length = 81))
    @test maximum(tr3.population[tr3.t.>0.1]) <= 1 + 1e-3
    @test tr3.population[end] < tr3.population[2]
    @test all(tr3.left .>= 0)
    @test all(tr3.right .>= 0)
    @test maximum(tr3.left) > 0

    # half jump at t = 0 (Σ|c|² = 1), and nothing above 1 away from it
    @test tr3.population[1] ≈ 0.25 rtol = 1e-1
    @test all(tr3.population[tr3.t.>=0.15] .<= 1 + 1e-3)
end
