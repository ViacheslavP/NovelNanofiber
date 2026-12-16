"""
A chain of tripod atoms near the fiber: positions `z` (λ̄, the free-space reduced
wavelength), excitation amplitudes `c`, and the guided wave number `k` (1/λ̄) the
chain is built for.

Amplitudes are normalized so that `sum(abs2, c) == 1`; a chain whose atoms all
sit in the ground state keeps `c` at zero. The guided phase between two atoms is
`k * Δz`, so `d = π/k` — half the guided wavelength — is what makes the chain
emit in phase.
"""
struct Chain
    z::Vector{Float64}
    c::Vector{ComplexF64}
    k::Float64

    function Chain(z::AbstractVector{<:Real}, c::AbstractVector{<:Complex}; k::Real = 1.0)
        length(z) == length(c) ||
            throw(DimensionMismatch("$(length(z)) positions but $(length(c)) amplitudes"))
        any(!isfinite, z) && throw(ArgumentError("positions must be finite"))
        zf = Float64.(z)
        issorted(zf) || throw(ArgumentError("positions must be sorted"))
        kf = Float64(k)
        (isfinite(kf) && kf > 0) || throw(ArgumentError("wave number k must be finite and positive"))
        cf = ComplexF64.(c)
        n = norm(cf)
        cf = n > 0 ? cf ./ n : cf
        new(zf, cf, kf)
    end
end

Base.length(ch::Chain) = length(ch.z)
Base.:(==)(a::Chain, b::Chain) = a.z == b.z && a.c == b.c && a.k == b.k

"""
    chain(n, d; k=1.0, random=false, rng=default_rng())

`n` atoms spaced by `d` (λ̄) from `z = 0`, all with equal amplitude. `k` is the
wave number (1/λ̄) the phases are measured with — `1.0` in free space, or
`mode.k` for a chain in the fiber, where `d = π/k` is half a guided wavelength.
With `random=true` the spacings are drawn uniformly from the same range and
sorted, so the chain length stays `≈ n*d`.
"""
function chain(n::Integer, d::Real; k::Real = 1.0, random::Bool = false,
    rng = Random.default_rng())
    n > 0 || throw(ArgumentError("chain needs at least one atom"))
    d > 0 || throw(ArgumentError("spacing must be positive"))
    z = random ? n * d .* sort(rand(rng, n)) : d .* collect(0:n-1)
    Chain(z, ones(ComplexF64, n); k = k)
end

"""
    excited_chain(n, d; kwargs...)

A chain sharing one excitation with the guided phase ramp `exp(-ikz)` along it.
"""
function excited_chain(n::Integer, d::Real; kwargs...)
    ch = chain(n, d; kwargs...)
    Chain(ch.z, ch.c .* exp.(-im .* ch.k .* ch.z); k = ch.k)
end

"""
    ground_chain(n, d; kwargs...)

A chain with no excitation.
"""
function ground_chain(n::Integer, d::Real; kwargs...)
    ch = chain(n, d; kwargs...)
    Chain(ch.z, zeros(ComplexF64, length(ch)); k = ch.k)
end

"""
    excited_atoms(chain)

Indices of the atoms that carry the initial excitation — the excited segment.
"""
excited_atoms(ch::Chain) = findall(!iszero, ch.c)

"""
    join_chains(a, b; gap)

Place `b` after `a`, leaving `gap` (λ̄) between the last atom of `a` and the
first of `b`, and carry the phase of the shift over to `b`.

The ramp of a chain is `exp(-ikz)`, so shifting a block by `offset` multiplies
its amplitudes by `exp(-ik·offset)`. The 2020 code used `exp(+ik·offset)` — a
sign slip that never showed up because every block it was applied to had zero
amplitudes, making the flip a global phase.
"""
function join_chains(a::Chain, b::Chain; gap::Real)
    gap >= 0 || throw(ArgumentError("gap must be non-negative"))
    isapprox(a.k, b.k) || throw(ArgumentError("chains were built for different k"))
    offset = gap + (isempty(a.z) ? 0.0 : a.z[end])
    z = vcat(a.z, b.z .+ offset)
    c = vcat(a.c, exp(-im * a.k * offset) .* b.c)
    Chain(z, c; k = a.k)
end
