@testset "resolvent and sweep" begin
    m = guided_mode()
    d = guided_half_wavelength(m)
    p = default_params()
    γ = gamma_wg(m, p.R)
    ch = excited_chain(1, d; k = m.k)

    ω = 0.37
    R = resolvent(p, m, ch, ω)
    @test size(R) == (1, 1)
    @test R[1, 1] ≈ -ω - im * γ / 2 rtol = 1e-12

    freqs = range(-4, 4; length = 4001)
    ψ = spectrum(p, m, ch, freqs; progress = false)
    @test size(ψ) == (1, length(freqs))
    @test ψ[1, :] ≈ [1 / (-w - im * γ / 2) for w in freqs] rtol = 1e-12

    # zero frequency is the resonance, and the linewidth is γ_wg, not γ_vac
    spec = abs2.(ψ[1, :])
    @test freqs[argmax(spec)] ≈ 0.0 atol = 2e-3
    half = maximum(spec) / 2
    width = freqs[spec.>=half][end] - freqs[spec.>=half][1]
    @test width ≈ γ rtol = 5e-3
    @test width > 1.0

    # the waveguide rate does drive the width: a thinner fiber gives another one
    thin = guided_mode(1.0, 1.45, 1.0)
    thin_chain = excited_chain(1, guided_half_wavelength(thin); k = thin.k)
    ψ_thin = spectrum(default_params(ar = 1.0, R = 1.5), thin, thin_chain, freqs; progress = false)
    @test !(ψ_thin[1, :] ≈ ψ[1, :])

    # two atoms are not two single atoms
    ψ2 = spectrum(p, m, excited_chain(2, d; k = m.k), freqs; progress = false)
    @test maximum(abs2.(ψ2[1, :]) .+ abs2.(ψ2[2, :])) != maximum(spec)

    # the Raman basis builds, solves and stays finite
    ψe = spectrum(p, m, excited_chain(3, d; k = m.k), range(-3, 3; length = 201);
        basis = :raman, progress = false)
    @test size(ψe) == (15, 201)
    @test all(isfinite, ψe)
    @test sum(abs2, ψe[:, 151]) > 0

    # dimensions: n for :elastic, n + 2n(n-1) for :raman
    for n in 2:6
        chn = excited_chain(n, d; k = m.k)
        @test basisdim(chn, :elastic) == n
        @test basisdim(chn, :raman) == n + 2n * (n - 1)
        @test size(supermatrix(p, m, chn, 0.0; basis = :raman), 1) == n + 2n * (n - 1)
    end
    @test basisdim(excited_chain(2, d; k = m.k), :raman) == 6
    @test basisdim(excited_chain(2, d; k = m.k), ElasticBasis()) == 2
    @test basisdim(excited_chain(2, d; k = m.k), RamanBasis()) == 6
    @test resolvent(p, m, ch, ω; basis = ElasticBasis()) == R
    @test_throws ArgumentError basisdim(excited_chain(1, d; k = m.k), :raman)
    @test_throws ArgumentError basisdim(excited_chain(3, d; k = m.k), :tripod)

    @test_throws ArgumentError spectrum(p, m, ch, freqs; basis = :raman)
end
