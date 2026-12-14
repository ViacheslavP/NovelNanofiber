@testset "scenarios" begin
    m = guided_mode()
    d = guided_half_wavelength(m)
    scs = scenarios(; n = 10, seed = 3, mode = m)
    @test length(scs) == 6
    @test [sc.name for sc in scs] ==
          ["dicke", "collective", "single_defect", "two_defects", "absorb_one_side", "absorb_env"]
    @test length(scs[1]) == 10
    @test all(length(sc) == 30 for sc in scs[2:end])
    @test all(issorted(sc.chain.z) for sc in scs)
    @test all(sum(abs2, sc.chain.c) ≈ 1 for sc in scs)

    collective = scs[2].chain
    @test collective.z[11] - collective.z[10] ≈ d     # mirror | excited | mirror
    @test collective.z[21] - collective.z[20] ≈ d
    @test argmax(abs2.(collective.c)) in 11:20

    single = scs[3].chain
    @test single.z[11] - single.z[10] ≈ d / 2
    @test single.z[21] - single.z[20] ≈ d
    @test argmax(abs2.(single.c)) in 1:10

    # every block sits on the lattice of half a guided wavelength
    for sc in scs
        gaps = diff(sc.chain.z)
        intra = gaps[abs.(gaps .- d) .< 1e-9]
        @test !isempty(intra)
        @test all(abs.(intra .* m.k .- π) .< 1e-9)   # k*d = π, the Bragg condition
    end

    # the seed fixes the random absorbers, and a different seed moves them
    @test scenarios(; n = 10, seed = 3, mode = m)[5].chain.z == scs[5].chain.z
    @test scenarios(; n = 10, seed = 4, mode = m)[5].chain.z != scs[5].chain.z
    # the mirrors are ordered, the absorbers are not
    @test diff(scs[5].chain.z[21:30]) != fill(d, 9)
end

@testset "journal" begin
    sc = scenarios(; n = 4)[1]
    t = range(0, 2; length = 11)
    m = guided_mode()
    tr = run_scenario(default_params(), m, sc; t = t, nof = 401, f_max = 50, progress = false)
    @test length(tr.t) == length(t)
    @test all(isfinite, tr.population)

    mktempdir() do dir
        path = write_journal(dir, sc, tr; meta = ["seed" => 1, "block_atoms" => 4])
        @test isfile(path)
        lines = readlines(path)
        @test lines[1] == join(TRACE_COLUMNS, ",")
        @test length(lines) == 1 + length(t)
        @test all(length(split(line, ",")) == length(TRACE_COLUMNS) for line in lines[2:end])
        vals = parse.(Float64, split(lines[2], ","))
        @test all(isfinite, vals)

        meta = read(joinpath(dir, "meta.toml"), String)
        @test occursin("seed = 1", meta)
        @test occursin("block_atoms = 4", meta)
    end

    meta = run_metadata(; seed = 1, n = 4, d = 0.5, t = t, nof = 401, f_max = 50,
        basis = "elastic")
    keys_ = first.(meta)
    @test "seed" in keys_
    @test "commit" in keys_
    @test "version" in keys_
    @test "julia" in keys_
    @test "frequencies" in keys_
    @test last(meta[findfirst(==("frequencies"), keys_)]) == 401
end
