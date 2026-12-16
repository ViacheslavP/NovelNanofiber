@testset "interaction kernel" begin
    m = guided_mode()
    d = guided_half_wavelength(m)
    p = default_params()
    ch = excited_chain(3, d; k = m.k)
    σ = sigma_blocks(p, m, ch, 0.0)

    @test size(σ) == (3, 3, 3, 3)
    # a single atom's own decay is γ_wg/2 in the resolvent, never here
    @test all(iszero, σ[1, 1, :, :])
    @test all(iszero, σ[2, 2, :, :])
    @test all(iszero, σ[3, 3, :, :])
    # the inter-atomic σσ coupling, against the 2020 run
    @test σ[1, 2, 3, 3] ≈ REF_SIGMA_12 rtol = 1e-6
    @test σ[1, 2, 3, 3] ≈ σ[2, 1, 3, 3] atol = 1e-15     # symmetric in the pair
    @test !iszero(σ[1, 2, 1, 1])

    V = supermatrix(p, m, ch, 0.0)
    @test size(V) == (3, 3)
    @test all(iszero, diag(V))
    @test V[1, 2] ≈ REF_SIGMA_12 rtol = 1e-6

    # frequency enters through the guided-mode phase, so V(ω) moves
    @test supermatrix(p, m, ch, 0.0) != supermatrix(p, m, ch, 5.0)

    # the Raman basis: elastic states plus two Raman states per atom pair
    Vr = supermatrix(p, m, ch, 0.0; basis = :raman)
    @test size(Vr) == (15, 15)
    @test all(iszero, diag(Vr))
    @test Vr[1:3, 1:3] ≈ V
    @test nnz(Vr) > nnz(sparse(V))
    @test nnz(Vr) == REF_RAMAN_NNZ
    # the whole matrix satisfies reciprocity |V| = |Vᵀ| and matches the 2020 code
    # entry by entry once the 2020 (sr, sr+1) sublevel swap on rows 1:3 is undone
    @test abs.(Matrix(Vr)) ≈ abs.(transpose(Matrix(Vr))) atol = 1e-14
    ref_unswapped = copy(REF_RAMAN_MATRIX)
    for initial in 1:3, s in 1:2
        sr = 3 + 2 * 2 * (initial - 1) + 2 * (s - 1) + 1
        ref_unswapped[initial, sr], ref_unswapped[initial, sr + 1] =
            REF_RAMAN_MATRIX[initial, sr + 1], REF_RAMAN_MATRIX[initial, sr]
    end
    @test maximum(abs, Vr - ref_unswapped) < 1e-11
    @test_throws ArgumentError supermatrix(p, m, excited_chain(1, d; k = m.k), 0.0; basis = :raman)
    @test_throws ArgumentError supermatrix(p, m, ch, 0.0; basis = :tripod)

    # the radiation-modes switch is real and satisfies the retarded Dicke limit
    σ_radiation = sigma_blocks(default_params(radiation = true), m, ch, 0.0)
    @test σ_radiation != σ
    @test all(iszero, σ_radiation[1, 1, :, :])
    @test sigma_blocks(default_params(radiation = true, ddi = 0.0), m, ch, 0.0) != σ
    k_close = NovelNanofiber.kernel(default_params(radiation = true), m,
        excited_chain(2, 1e-3; k = m.k))
    @test imag(k_close.D1[1, 2]) ≈ -2 / 3 rtol = 1e-4
    @test imag(k_close.D1[1, 2] + k_close.D2[1, 2]) ≈ -2 / 3 rtol = 1e-4
    @test iszero(k_close.D2[1, 1])

    # default_params(mode) inherits fiber geometry; invalid params are rejected
    thin_m = guided_mode(1.0, 1.5, 1.0)
    thin_p = default_params(thin_m)
    @test thin_p.n0 == thin_m.n
    @test thin_p.ar == thin_m.ar
    @test thin_p.R ≈ 1.5 * thin_m.ar
    @test_throws ArgumentError default_params(γ = 0.0)
    @test_throws ArgumentError default_params(n0 = 1.0)
    @test_throws ArgumentError default_params(ddi = -1.0)

    # AbstractBasis instances match their symbolic aliases
    @test supermatrix(p, m, ch, 0.0; basis = ElasticBasis()) == V
    @test supermatrix(p, m, ch, 0.0; basis = RamanBasis()) == Vr

    # a chain or params built for another mode is refused, not silently mixed
    @test_throws ArgumentError sigma_blocks(p, m, excited_chain(3, 0.5), 0.0)
    @test_throws ArgumentError sigma_blocks(default_params(n0 = 1.5), m, ch, 0.0)
    @test_throws ArgumentError sigma_blocks(default_params(ar = 1.0), m, ch, 0.0)

    # a pair at half a guided wavelength is purely absorptive: no level shift
    pair = supermatrix(p, m, excited_chain(2, d; k = m.k), 0.0)
    @test real(pair[1, 2]) ≈ 0 atol = 1e-12
    @test imag(pair[1, 2]) > 0
end
