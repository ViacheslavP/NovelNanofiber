#!/usr/bin/env julia
#
# Regenerate the journal: every scenario from the 2020 calculation, written to
# journal/<timestamp>/ together with the metadata that fixes the run.
#
#   julia --project=. scripts/run_journal.jl [--n 100] [--nof 4000] [--fmax 400]
#                                            [--basis elastic|raman]
#                                            [--method propagator|spectrum]
#                                            [--window hann|gauss|tukey|none]
#                                            [--seed 1] [--out journal]

using NovelNanofiber
using Dates
using Printf

const KNOWN_FLAGS = Set(["n", "nof", "fmax", "seed", "basis", "method", "window", "out"])

# Parse `--key value` and `--key=value`; last occurrence wins, unknown flags fail loudly.
function parse_cli(args::AbstractVector{<:AbstractString})
    raw = Dict{String, String}()
    i = 1
    while i <= length(args)
        a = args[i]
        startswith(a, "--") || error("unexpected positional argument: $a")
        body = a[3:end]
        if occursin('=', body)
            key, val = split(body, '='; limit = 2)
            key in KNOWN_FLAGS || error("unknown option --$key")
            raw[String(key)] = String(val)
            i += 1
        else
            key = String(body)
            key in KNOWN_FLAGS || error("unknown option --$key")
            i < length(args) || error("missing value after --$key")
            raw[key] = String(args[i + 1])
            i += 2
        end
    end

    n = parse(Int, get(raw, "n", "100"))
    nof = parse(Int, get(raw, "nof", "4000"))
    f_max = parse(Float64, get(raw, "fmax", "400"))
    seed = parse(Int, get(raw, "seed", "1"))
    basis = Symbol(get(raw, "basis", "elastic"))
    method = Symbol(get(raw, "method", "propagator"))
    window = Symbol(get(raw, "window", "hann"))
    out_root = get(raw, "out", "journal")

    n > 0 || error("--n must be positive")
    nof > 1 || error("--nof must be > 1")
    (isfinite(f_max) && f_max > 0) || error("--fmax must be finite and positive")
    basis in (:elastic, :raman) || error("--basis must be elastic or raman")
    method in (:propagator, :spectrum) || error("--method must be propagator or spectrum")
    window in (:none, :tukey, :hann, :gauss) || error("--window must be none, tukey, hann or gauss")

    (n = n, nof = nof, f_max = f_max, seed = seed, basis = basis,
        method = method, window = window, out_root = out_root,
        has_grid_flags = haskey(raw, "nof") || haskey(raw, "fmax"))
end

function main(args = ARGS)
    cfg = parse_cli(args)

    t = range(-1, 8; length = 2000)
    stamp = Dates.format(now(UTC), dateformat"yyyy-mm-dd_HHMMSS")
    dir = joinpath(cfg.out_root, stamp * "_n$(cfg.n)_$(cfg.basis)_$(cfg.method)")

    mode = guided_mode()
    params = default_params(mode)
    γ = gamma_wg(mode, params.R; γ = params.γ, λ = params.λ, full_mode = params.full_mode)

    @printf("mode: k = %.9f  vg = %.9f  γ_wg = %.6f\n", mode.k, mode.vg, γ)
    @printf("basis: %s   method: %s   window: %s\n", cfg.basis, cfg.method, cfg.window)
    cfg.method === :spectrum &&
        @printf("grid: %d frequencies on ±%g, %d time points on [%g, %g]\n",
            cfg.nof, cfg.f_max, length(t), first(t), last(t))
    cfg.method === :propagator && @printf("time: %d points on [%g, %g]\n", length(t), first(t), last(t))
    println("journal: ", dir)

    # only the inputs of the run: k, v_g and gamma_wg come out of (ω, n, a, R) and
    # are printed above, not recorded as if they were parameters
    meta = run_metadata(; seed = cfg.seed, n = cfg.n, d = guided_half_wavelength(mode),
        t, nof = cfg.nof, f_max = cfg.f_max, basis = string(cfg.basis),
        extra = ["method" => string(cfg.method), "window" => string(cfg.window),
            "fiber_radius" => mode.ar, "fiber_index" => mode.n,
            "chain_radius" => params.R, "gamma" => params.γ, "lambda" => params.λ,
            "full_mode" => params.full_mode, "radiation" => params.radiation,
            "ddi" => params.ddi, "mode_cutoff" => params.L])
    # the frequency grid and the window mean nothing for the residue transform
    if cfg.method === :propagator
        filter!(kv -> first(kv) ∉ ("frequencies", "f_max", "window"), meta)
        cfg.has_grid_flags &&
            @warn "--nof/--fmax are ignored by --method propagator (no frequency grid)"
    end

    for sc in scenarios(; n = cfg.n, seed = cfg.seed, mode)
        @printf("  %-16s %3d atoms  ", sc.name, length(sc))
        dim = basisdim(sc.chain, cfg.basis)
        elapsed = @elapsed begin
            tr = cfg.method === :propagator ?
                 propagator_trace(params, mode, sc.chain, t; basis = cfg.basis) :
                 run_scenario(params, mode, sc; t, nof = cfg.nof, f_max = cfg.f_max,
                     basis = cfg.basis, window = cfg.window, progress = false)
            write_journal(dir, sc, tr; meta = meta)
        end
        @printf("dim %4d  done in %5.1f s   max population %.4f\n", dim, elapsed, maximum(tr.population))
    end

    println("wrote ", dir)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
