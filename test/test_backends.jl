struct _MockBackend <: AbstractBackend
    calls::Vector{Symbol}
end

function NovelNanofiber.solve_spectrum(b::_MockBackend, k, p, m, basis, ψ0, γ, freqs;
    progress::Bool = true)
    push!(b.calls, :spectrum)
    NovelNanofiber.solve_spectrum(CPUBackend(), k, p, m, basis, ψ0, γ, freqs; progress = progress)
end

function NovelNanofiber.fourier_matmul(b::_MockBackend, t, freqs, ψw, dω)
    push!(b.calls, :fourier)
    NovelNanofiber.fourier_matmul(CPUBackend(), t, freqs, ψw, dω)
end

@testset "backends and CUDA extension" begin
    m = guided_mode()
    d = guided_half_wavelength(m)
    p = default_params(m)
    ch = excited_chain(4, d; k = m.k)

    # CUDABackend validation and clean error when CUDA.jl is not loaded
    @test CUDABackend().batch_size == 64
    @test CUDABackend(batch_size = 16).batch_size == 16
    @test_throws ArgumentError CUDABackend(batch_size = 0)
    @test_throws ArgumentError CUDABackend(batch_size = -4)

    freqs = range(-10, 10; length = 21)
    t = range(0, 2; length = 11)
    ψ = spectrum(p, m, ch, freqs; progress = false)
    @test_throws ArgumentError spectrum(p, m, ch, freqs; backend = CUDABackend(), progress = false)
    @test_throws ArgumentError inverse_fourier(ψ, freqs, t; backend = CUDABackend())
    @test_throws ArgumentError temporal_trace(ch, ψ, freqs, t; backend = CUDABackend())
    @test_throws ArgumentError NovelNanofiber.solve_linear(CUDABackend(),
        resolvent(p, m, ch, 0.0), ch.c)

    # Open/Closed custom AbstractBackend dispatch seam
    mock = _MockBackend(Symbol[])
    sc = Scenario("mock", ch)
    tr_cpu = run_scenario(p, m, sc; t = t, nof = 21, f_max = 10, progress = false)
    tr_mock = run_scenario(p, m, sc; t = t, nof = 21, f_max = 10,
        backend = mock, progress = false)
    @test mock.calls == [:spectrum, :fourier]
    @test tr_mock.population ≈ tr_cpu.population rtol = 1e-12

    # Exact verification of the GPU kernel's precomputed elastic resolvent formula
    for rad in (false, true)
        pr = default_params(m; radiation = rad)
        k = NovelNanofiber.kernel(pr, m, ch)
        f = NovelNanofiber._elastic_freq_factors(k, pr, m)
        γ = gamma_wg(m, pr.R; γ = pr.γ, λ = pr.λ, full_mode = pr.full_mode)
        for ω in (-250.0, 0.0, 3.7, 400.0)
            R_ref = resolvent(pr, m, ch, ω)
            R_ker = [i == j ? ComplexF64(-ω, -γ / 2) :
                     f.A_guided[i, j] * cis(f.α * ω * k.rpos[i, j]) + f.V_static[i, j]
                     for i in 1:length(ch), j in 1:length(ch)]
            @test maximum(abs, R_ker - R_ref) < 1e-14
        end
    end

    # Extension file parses cleanly even without CUDA.jl installed
    ext_path = joinpath(@__DIR__, "..", "ext", "NovelNanofiberCUDAExt.jl")
    @test isfile(ext_path)
    expr = Meta.parseall(read(ext_path, String))
    @test expr.head == :toplevel
end
