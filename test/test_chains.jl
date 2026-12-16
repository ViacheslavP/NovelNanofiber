@testset "chains" begin
    ch = chain(5, 0.5)
    @test length(ch) == 5
    @test ch.z ≈ [0.0, 0.5, 1.0, 1.5, 2.0]
    @test sum(abs2, ch.c) ≈ 1
    @test all(ch.c .≈ ch.c[1])

    excited = excited_chain(4, 0.5)
    @test excited.k == 1.0
    @test excited.c ≈ exp.(-im .* excited.z) ./ 2
    @test sum(abs2, excited.c) ≈ 1

    ground = ground_chain(3, 0.5)
    @test all(iszero, ground.c)
    @test norm(ground.c) == 0

    @test_throws ArgumentError chain(0, 0.5)
    @test_throws ArgumentError chain(3, -1.0)
    @test_throws DimensionMismatch Chain([0.0, 1.0], [1.0 + 0im])
    @test_throws ArgumentError Chain([1.0, 0.0], [1.0 + 0im, 1.0 + 0im])
    @test_throws ArgumentError Chain([0.0, Inf], [1.0 + 0im, 1.0 + 0im])
    @test_throws ArgumentError Chain([0.0, 1.0], [1.0 + 0im, 1.0 + 0im]; k = 0.0)
    @test_throws ArgumentError Chain([0.0, 1.0], [1.0 + 0im, 1.0 + 0im]; k = -1.0)
    @test_throws ArgumentError Chain([0.0, 1.0], [1.0 + 0im, 1.0 + 0im]; k = Inf)

    a = ground_chain(3, 0.5)
    b = ground_chain(2, 0.5)
    joined = join_chains(a, b; gap = 0.25)
    @test length(joined) == 5
    @test issorted(joined.z)
    @test joined.z[4] - joined.z[3] ≈ 0.25
    @test joined.z[end] ≈ 1.75

    # the phase of the incoming block is carried over, not dropped
    excited_join = join_chains(ground_chain(1, 0.5), excited_chain(1, 0.5); gap = 0.25)
    @test abs2(excited_join.c[2]) ≈ 1
    @test angle(excited_join.c[2] / exp(-im * 0.25)) ≈ 0 atol = 1e-12

    # the guided wave number travels with the chain and sets the phase
    mode = guided_mode()
    km = mode.k
    d = guided_half_wavelength(mode)
    ech = excited_chain(3, d; k = km)
    @test ech.k == km
    @test guided_wavelength(mode) ≈ 2π / km
    @test d ≈ guided_wavelength(mode) / 2
    @test km * d ≈ π                                        # half a guided wavelength
    @test_throws ArgumentError join_chains(ech, ground_chain(2, d; k = 2π); gap = d)

    rng_a = chain(5, 0.5; random = true, rng = MersenneTwister(7))
    rng_b = chain(5, 0.5; random = true, rng = MersenneTwister(7))
    @test rng_a.z == rng_b.z
    @test issorted(rng_a.z)
    @test all(diff(rng_a.z) .>= 0)
end
