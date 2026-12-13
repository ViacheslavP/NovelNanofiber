"""
A chain of two-level atoms: positions `z` (λ̄) and excitation amplitudes `c`.

Amplitudes are normalized so that `sum(abs2, c) == 1`; a chain whose atoms all
sit in the ground state keeps `c` at zero.
"""
struct Chain
    z::Vector{Float64}
    c::Vector{ComplexF64}

    function Chain(z::AbstractVector{<:Real}, c::AbstractVector{<:Complex})
        length(z) == length(c) ||
            throw(DimensionMismatch("$(length(z)) positions but $(length(c)) amplitudes"))
        any(!isfinite, z) && throw(ArgumentError("positions must be finite"))
        zf = Float64.(z)
        issorted(zf) || throw(ArgumentError("positions must be sorted"))
        cf = ComplexF64.(c)
        n = norm(cf)
        cf = n > 0 ? cf ./ n : cf
        new(zf, cf)
    end
end

Base.length(ch::Chain) = length(ch.z)
Base.:(==)(a::Chain, b::Chain) = a.z == b.z && a.c == b.c

"""
    chain(n, d; random=false, rng=default_rng())

`n` atoms spaced by `d` (λ̄) from `z = 0`, all with equal amplitude.
With `random=true` the spacings are drawn uniformly from the same range and
sorted, so the chain length stays `≈ n*d`.
"""
function chain(n::Integer, d::Real; random::Bool = false, rng = Random.default_rng())
    n > 0 || throw(ArgumentError("chain needs at least one atom"))
    d > 0 || throw(ArgumentError("spacing must be positive"))
    z = random ? n * d .* sort(rand(rng, n)) : d .* collect(0:n-1)
    Chain(z, ones(ComplexF64, n))
end

"""
    excited_chain(n, d; kwargs...)

A chain sharing one excitation with the phase ramp `exp(-2πi z)` along it.
"""
function excited_chain(n::Integer, d::Real; kwargs...)
    ch = chain(n, d; kwargs...)
    Chain(ch.z, ch.c .* exp.(-2π * im .* ch.z))
end

"""
    ground_chain(n, d; kwargs...)

A chain with no excitation.
"""
function ground_chain(n::Integer, d::Real; kwargs...)
    ch = chain(n, d; kwargs...)
    Chain(ch.z, zeros(ComplexF64, length(ch)))
end

"""
    join_chains(a, b; gap)

Place `b` after `a`, leaving `gap` (λ̄) between the last atom of `a` and the
first of `b`, and carry the propagation phase `exp(2πi * offset)` over to `b`.
"""
function join_chains(a::Chain, b::Chain; gap::Real)
    gap >= 0 || throw(ArgumentError("gap must be non-negative"))
    offset = gap + (isempty(a.z) ? 0.0 : a.z[end])
    z = vcat(a.z, b.z .+ offset)
    c = vcat(a.c, exp(2π * im * offset) .* b.c)
    Chain(z, c)
end
