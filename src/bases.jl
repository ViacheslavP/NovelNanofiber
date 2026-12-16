"""
Hilbert-space basis abstractions for the single-excitation Dyson equation.

Subtypes of [`AbstractBasis`](@ref) define:

* [`basisdim`](@ref) — Hilbert-space dimension for a given [`Chain`](@ref);
* `build_supermatrix(σ, na, basis)` — inter-atomic coupling matrix `V`;
* `excited_segment_states(ch, basis)` — basis indices whose excited atom lies in
  the initially excited segment of `ch`.

The built-in bases are [`ElasticBasis`](@ref) (`:elastic`) and
[`RamanBasis`](@ref) (`:raman`). Public functions accept either an
`AbstractBasis` instance or its symbolic alias.
"""
abstract type AbstractBasis end

"""
    ElasticBasis()

Elastic (`σ→σ`) single-excitation basis with one state `|e_i⟩` per atom
(`dim = n`).
"""
struct ElasticBasis <: AbstractBasis end

"""
    RamanBasis()

Single-Raman basis (`dim = n + 2n(n-1)`): elastic states `|e_i⟩` plus the two
Raman ground-sublevel states (`m = -1, 0`) per atom pair.
"""
struct RamanBasis <: AbstractBasis end

const _NAMED_BASES = Dict{Symbol, AbstractBasis}(
    :elastic => ElasticBasis(),
    :raman => RamanBasis(),
)

resolve_basis(b::AbstractBasis) = b
function resolve_basis(b::Symbol)
    get(_NAMED_BASES, b) do
        throw(ArgumentError("unknown basis $b, expected :elastic or :raman"))
    end
end

"""
    basisdim(chain, basis)

Hilbert-space dimension for `chain` in `basis`: `n` for `:elastic` /
[`ElasticBasis`](@ref), `n + 2n(n-1)` for `:raman` / [`RamanBasis`](@ref).
"""
basisdim(ch::Chain, ::ElasticBasis) = length(ch)
function basisdim(ch::Chain, ::RamanBasis)
    n = length(ch)
    n < 2 && throw(ArgumentError("the Raman basis needs at least two atoms"))
    n + 2 * n * (n - 1)
end
basisdim(ch::Chain, basis::Symbol) = basisdim(ch, resolve_basis(basis))

function initial_state(ch::Chain, dim::Int)
    dim >= length(ch) || throw(ArgumentError("basis is smaller than the chain"))
    vcat(ch.c, zeros(ComplexF64, dim - length(ch)))
end
initial_state(ch::Chain, basis::Union{Symbol, AbstractBasis}) =
    initial_state(ch, basisdim(ch, basis))

# Single source of truth for the Raman state layout:
#   state = na + 2(na - 1) * kk + 2 * s_rel + gk + 1
# where kk ∈ 0:(na-1) is the 0-based Raman atom, s_rel ∈ 0:(na-2) is the 0-based
# relative index of the excited atom ni != kk, and gk ∈ {0, 1} maps to
# ground sublevels {m = -1 (block index 1), m = 0 (block index 2)}.
@inline _raman_state_index(na::Int, kk::Int, s_rel::Int, gk::Int) =
    na + 2 * (na - 1) * kk + 2 * s_rel + gk + 1

@inline function _raman_state_decode(state::Int, na::Int)
    stride = 2 * (na - 1)
    rel = state - na - 1
    kk = rel ÷ stride
    rem_ = rel % stride
    ni = rem_ ÷ 2
    gk = rem_ % 2
    ni += (ni >= kk ? 1 : 0)
    (kk, ni, gk)
end

function build_supermatrix(σ, na::Int, ::ElasticBasis)
    V = Matrix{ComplexF64}(undef, na, na)
    for j in 1:na, i in 1:na
        V[i, j] = i == j ? 0.0 + 0.0im : σ[i, j, 3, 3]
    end
    V
end

function build_supermatrix(σ, na::Int, ::RamanBasis)
    na >= 2 || throw(ArgumentError("the extended basis needs at least two atoms"))
    dim = na + 2 * na * (na - 1)
    rows = Int[]
    cols = Int[]
    vals = ComplexF64[]
    function pushblock!(i::Int, j::Int, v::ComplexF64)
        iszero(v) && return nothing
        push!(rows, i)
        push!(cols, j)
        push!(vals, v)
        nothing
    end
    for initial in 1:dim
        if initial <= na
            for s in 1:(na - 1)
                sr = _raman_state_index(na, initial - 1, s - 1, 0)
                ne = s + (s >= initial ? 1 : 0)
                pushblock!(initial, ne, σ[initial, ne, 3, 3])
                pushblock!(initial, sr, σ[initial, ne, 3, 1])
                pushblock!(initial, sr + 1, σ[initial, ne, 3, 2])
            end
        else
            kk, ni, gk = _raman_state_decode(initial, na)
            for s in 1:(na - 1)
                ne = s + (s - 1 >= kk ? 1 : 0)
                sr = _raman_state_index(na, kk, s - 1, gk)
                sr == initial && continue
                pushblock!(initial, sr, σ[ni + 1, ne, 3, 3])
            end
            s_rel = ni < kk ? kk - 1 : kk
            sr = _raman_state_index(na, ni, s_rel, 0)
            pushblock!(initial, kk + 1, σ[ni + 1, kk + 1, gk + 1, 3])
            pushblock!(initial, sr, σ[ni + 1, kk + 1, gk + 1, 1])
            pushblock!(initial, sr + 1, σ[ni + 1, kk + 1, gk + 1, 2])
        end
    end
    sparse(rows, cols, vals, dim, dim)
end

excited_segment_states(ch::Chain, ::ElasticBasis) = excited_atoms(ch)

function excited_segment_states(ch::Chain, ::RamanBasis)
    na = length(ch)
    dim = basisdim(ch, RamanBasis())
    seg = excited_atoms(ch)
    inseg = falses(na)
    inseg[seg] .= true
    idx = copy(seg)
    for state in (na + 1):dim
        _, ni, _ = _raman_state_decode(state, na)
        inseg[ni + 1] && push!(idx, state)
    end
    idx
end

excited_segment_states(ch::Chain, basis::Symbol) =
    excited_segment_states(ch, resolve_basis(basis))

function _infer_basis(ch::Chain, dim::Int)
    na = length(ch)
    dim == na && return ElasticBasis()
    na >= 2 && dim == na + 2 * na * (na - 1) && return RamanBasis()
    throw(DimensionMismatch("state dimension $dim does not match :elastic ($na) or :raman for $na atoms"))
end
