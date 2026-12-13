#!/usr/bin/env julia
#
# Regenerate the journal: every scenario from the 2020 calculation, written to
# journal/<timestamp>/ together with the metadata that fixes the run.
#
#   julia --project=. scripts/run_journal.jl [--n=100] [--nof=4000] [--fmax=400] [--out=journal]

using NovelNanofiber
using Dates
using Printf

function argval(name, default)
    flag = "--" * name
    idx = findfirst(==(flag), ARGS)
    idx === nothing && return default
    return ARGS[idx+1]
end

n = parse(Int, argval("n", "100"))
nof = parse(Int, argval("nof", "4000"))
f_max = parse(Float64, argval("fmax", "400"))
seed = parse(Int, argval("seed", "1"))
out_root = argval("out", "journal")

t = range(-1, 8; length = 2000)
stamp = Dates.format(now(UTC), dateformat"yyyy-mm-dd_HHMMSS")
dir = joinpath(out_root, stamp * "_n$(n)")

mode = guided_mode()
params = default_params()
γ = gamma_wg(mode, params.R)

@printf("mode: k = %.9f  vg = %.9f  γ_wg = %.6f\n", mode.k, mode.vg, γ)
@printf("grid: %d frequencies on ±%g, %d time points on [%g, %g]\n",
    nof, f_max, length(t), first(t), last(t))
println("journal: ", dir)

meta = run_metadata(; seed, n, d = 0.5, t, nof, f_max, solver = "elastic",
    extra = ["mode_k" => mode.k, "mode_vg" => mode.vg, "gamma_wg" => γ,
        "chain_radius" => params.R, "fiber_radius" => params.ar])

for sc in scenarios(; n, d = 0.5, seed)
    @printf("  %-16s %3d atoms  ", sc.name, length(sc))
    elapsed = @elapsed begin
        tr = run_scenario(params, mode, sc; t, nof, f_max, progress = false)
        write_journal(dir, sc, tr; meta = meta)
    end
    @printf("done in %5.1f s   max population %.4f\n", elapsed, maximum(tr.population))
end

println("wrote ", dir)
