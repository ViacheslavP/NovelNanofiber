"""
The journal: one directory per run, one CSV per scenario, plus `meta.toml`
recording what produced it — the inputs of the run and the two identifiers that
pin the code (`commit`, `version`). Derived numbers such as `k`, `v_g` or
`γ_wg` are deliberately left out: they are outputs.

    journal/2026-12-13_2210/
        meta.toml
        dicke.csv
        collective.csv
        ...

A run is reproducible from `meta.toml` alone: the parameters, the seed, the
commit and the Julia version are all in it.
"""

const TRACE_COLUMNS = ("t", "population", "initial_overlap", "inplace", "left_pulse", "right_pulse")

"""
    write_journal(dir, scenario, trace; meta=[])

Write one scenario's trace as `dir/<name>.csv` and (optionally) the run metadata
as `dir/meta.toml`.
"""
function write_journal(dir::AbstractString, sc::Scenario, tr;
    meta::AbstractVector = Pair{String,Any}[])
    mkpath(dir)
    path = joinpath(dir, sc.name * ".csv")
    open(path, "w") do io
        println(io, join(TRACE_COLUMNS, ","))
        for i in eachindex(tr.t)
            @printf(io, "%.10e,%.10e,%.10e,%.10e,%.10e,%.10e\n",
                tr.t[i], tr.population[i], tr.initial[i], tr.inplace[i], tr.left[i], tr.right[i])
        end
    end
    isempty(meta) || write_meta(dir, meta)
    path
end

"""
    write_meta(dir, meta)

Write `dir/meta.toml`. Strings are quoted, everything else goes through
`string`, so numbers, booleans and dates land as TOML scalars.
"""
function write_meta(dir::AbstractString, meta::AbstractVector)
    mkpath(dir)
    path = joinpath(dir, "meta.toml")
    open(path, "w") do io
        for (key, value) in meta
            println(io, key, " = ", _toml_value(value))
        end
    end
    path
end

function _git_commit()
    try
        repo = dirname(@__DIR__)
        rev = readchomp(`git -C $repo rev-parse --short HEAD`)
        dirty = !isempty(strip(read(`git -C $repo status --porcelain --untracked-files=no`, String)))
        dirty ? rev * "-dirty" : rev
    catch
        "unknown"
    end
end

function _package_version()
    try
        string(pkgversion(@__MODULE__))
    catch
        "unknown"
    end
end

_toml_value(v::AbstractString) = repr(String(v))
_toml_value(v::Bool) = v ? "true" : "false"
_toml_value(v::Real) = string(v)
_toml_value(v::AbstractVector) = "[" * join(_toml_value.(v), ", ") * "]"
_toml_value(v) = repr(string(v))

"""
    run_metadata(; kwargs...)

The metadata every journal run records.
"""
function run_metadata(; seed::Integer, n::Integer, d::Real, t, nof::Integer,
    f_max::Real, basis::AbstractString, extra::AbstractVector = Pair{String,Any}[])
    meta = Pair{String,Any}[
        "date" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SSZ"),
        "commit" => _git_commit(),
        "version" => _package_version(),
        "julia" => string(VERSION),
        "seed" => seed,
        "block_atoms" => n,
        "spacing" => d,
        "frequencies" => nof,
        "f_max" => f_max,
        "time_min" => minimum(t),
        "time_max" => maximum(t),
        "time_points" => length(t),
        "basis" => basis,
    ]
    append!(meta, extra)
    meta
end
