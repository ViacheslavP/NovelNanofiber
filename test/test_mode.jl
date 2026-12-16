@testset "guided mode" begin
    m = guided_mode()
    @test m.k ≈ REF_K rtol = 1e-9
    @test m.vg ≈ REF_VG rtol = 1e-8
    @test m.vp ≈ m.ω / m.k
    @test 0 < m.vg < 1
    @test m.ω == 1.0
    @test m.n == 1.45
    @test m.ar ≈ 2π * 200 / 780

    # above the single-mode cutoff or invalid geometry
    @test_throws ArgumentError guided_mode(1.0, 1.45, 10.0)
    @test_throws ArgumentError guided_mode(0.0, 1.45, 1.0)
    @test_throws ArgumentError guided_mode(1.0, 1.0, 1.0)
    @test_throws ArgumentError guided_mode(1.0, 1.45, -1.0)

    p = default_params()
    @test real(field(m, :E, p.R)) ≈ 0 atol = 1e-15
    @test imag(field(m, :E, p.R)) ≈ imag(REF_E) rtol = 1e-9
    @test imag(field(m, :dE, p.R)) ≈ imag(REF_DE) rtol = 1e-9
    @test real(field(m, :Ez, p.R)) ≈ REF_EZ rtol = 1e-9
    @test_throws ArgumentError field(m, :Hphi, p.R)

    # ∫ ε(r)|E|² dS = 1: the profile is normalised, not just scaled
    energy(r) = r * (abs2(field(m, :E, r)) + abs2(field(m, :dE, r)) + abs2(field(m, :Ez, r)))
    inner = quadgk(energy, 0, m.ar)[1]
    outer = quadgk(energy, m.ar, Inf)[1]
    @test 2π * (outer + m.n^2 * inner) ≈ 1 rtol = 1e-8

    @test gamma_wg(m, p.R) ≈ REF_GAMMA_WG rtol = 1e-9
    @test gamma_wg(m, p.R) > 1                            # guided mode adds decay
    @test gamma_wg(m, p.R; γ = 2.0) > gamma_wg(m, p.R)    # scales with the vacuum rate

    # the rate follows the vacuum rate, and the wavelength, the same way dipole does
    @test gamma_wg(m, p.R; γ = 2.0) ≈ 2 * gamma_wg(m, p.R) rtol = 1e-12
    @test gamma_wg(m, p.R; λ = 2.0) > gamma_wg(m, p.R)      # d₀₀² ∝ λ³
    @test gamma_wg(m, p.R; full_mode = false) < gamma_wg(m, p.R)
    @test guided_wavelength(m) ≈ 2π / m.k
    @test guided_half_wavelength(m) ≈ π / m.k
    @test m.k * guided_half_wavelength(m) ≈ π               # one π of phase per atom
    @test_throws ArgumentError gamma_wg(m, 0.0)
    @test_throws ArgumentError gamma_wg(m, p.R; γ = 0.0)
    @test_throws ArgumentError gamma_wg(m, p.R; λ = -1.0)

    thinner = guided_mode(1.0, 1.45, 1.0)
    @test gamma_wg(thinner, 1.5) != gamma_wg(m, p.R)
    @test gamma_wg(thinner, 1.5) > 1
end
