#!/usr/bin/env julia
#
# Regenerate the journal: every scenario from the 2020 calculation, written to
# journal/<timestamp>/ together with the metadata that fixes the run.
#
#   julia --project=. scripts/run_journal.jl [--n 100] [--nof 4000] [--fmax 400]
#                                            [--basis elastic|raman]
#                                            [--method propagator|spectrum]
#                                            [--window hann|gauss|tukey|none] [--out journal]

using NovelNanofiber
using Dates
using Printf

# accepts both `--n 100` and `--n=100`; last occurrence wins
function argval(name, default)
    flag = "--" * name
    prefix = flag * "="
    val = default
    i = 1
    while i <= length(ARGS)
        a = ARGS[i]
        if a == flag
            i < length(ARGS) || error("missing value after $flag")
            val = ARGS[i + 1]
            i += 2
        elseif startswith(a, prefix)
            val = split(a, "="; limit = 2)[2]
            i += 1
        else
            i += 1
        end
    end
    return val
end

n = parse(Int, argval("n", "100"))
nof = parse(Int, argval("nof", "4000"))
f_max = parse(Float64, argval("fmax", "400"))
seed = parse(Int, argval("seed", "1"))
basis = Symbol(argval("basis", "elastic"))
method = Symbol(argval("method", "propagator"))
window = Symbol(argval("window", "hann"))
out_root = argval("out", "journal")
basis in (:elastic, :raman) || error("--basis must be elastic or raman")
method in (:propagator, :spectrum) || error("--method must be propagator or spectrum")
window in (:none, :tukey, :hann, :gauss) || error("--window must be none, tukey, hann or gauss")

t = range(-1, 8; length = 2000)
stamp = Dates.format(now(UTC), dateformat"yyyy-mm-dd_HHMMSS")
dir = joinpath(out_root, stamp * "_n$(n)_$(basis)_$(method)")

mode = guided_mode()
params = default_params()
γ = gamma_wg(mode, params.R; γ = params.γ, λ = params.λ, full_mode = params.full_mode)

@printf("mode: k = %.9f  vg = %.9f  γ_wg = %.6f\n", mode.k, mode.vg, γ)
@printf("basis: %s   method: %s   window: %s\n", basis, method, window)
method === :spectrum &&
    @printf("grid: %d frequencies on ±%g, %d time points on [%g, %g]\n",
        nof, f_max, length(t), first(t), last(t))
method === :propagator && @printf("time: %d points on [%g, %g]\n", length(t), first(t), last(t))
println("journal: ", dir)

# only the inputs of the run: k, v_g and gamma_wg come out of (ω, n, a, R) and
# are printed above, not recorded as if they were parameters
meta = run_metadata(; seed, n, d = guided_half_wavelength(mode), t, nof, f_max, basis = string(basis),
    extra = ["method" => string(method), "window" => string(window),
        "fiber_radius" => mode.ar, "fiber_index" => mode.n,
        "chain_radius" => params.R, "gamma" => params.γ, "lambda" => params.λ,
        "full_mode" => params.full_mode, "radiation" => params.radiation,
        "ddi" => params.ddi, "mode_cutoff" => params.L])
# the frequency grid and the window mean nothing for the residue transform
if method === :propagator
    filter!(kv -> first(kv) ∉ ("frequencies", "f_max", "window"), meta)
    (argval("nof", "") != "" || argval("fmax", "") != "") &&
        @warn "--nof/--fmax are ignored by --method propagator (no frequency grid)"
end

for sc in scenarios(; n, seed, mode)
    @printf("  %-16s %3d atoms  ", sc.name, length(sc))
    dim = basisdim(sc.chain, basis)
    elapsed = @elapsed begin
        tr = method === :propagator ?
             propagator_trace(params, mode, sc.chain, t; basis = basis) :
             run_scenario(params, mode, sc; t, nof, f_max, basis, window, progress = false)
        write_journal(dir, sc, tr; meta = meta)
    end
    @printf("dim %4d  done in %5.1f s   max population %.4f\n", dim, elapsed, maximum(tr.population))
end

println("wrote ", dir)
