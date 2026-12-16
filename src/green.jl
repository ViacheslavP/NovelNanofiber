"""
The interaction kernel: the 3×3 atomic block `σ[i, j]` and the matrix `V` built
from it.

`σ[i, j]` couples atoms `i` and `j` through the guided mode (plus the free-space
Green's function when `radiation = true`). Its **diagonal is zero**: a single
atom's own decay is `γ_wg/2` in the resolvent, so keeping it here too would
count it twice.

The resolvent at detuning `ω` (zero is resonance) is

    R(ω) = (-ω - i γ_wg/2) I + V(ω),        ψ(ω) = R(ω)⁻¹ ψ₀

with `V[i, j] = σ[i, j][σ⁺σ⁺]` for the elastic basis, so the pole of a single
atom sits at `ω = -i γ_wg/2` and its linewidth is `γ_wg`.
"""
struct GreenParams
    γ::Float64
    λ::Float64
    n0::Float64
    ar::Float64
    R::Float64
    L::Float64
    full_mode::Bool
    radiation::Bool
    ddi::Float64
end

"""
    default_params(; kwargs...)

Silica nanofiber of radius 200 nm for the Rb line at 780 nm, atoms at `1.5a`
from the axis, free-space decay `γ = 1`, radiation modes off (the shipped model
keeps only the guided mode).
"""
function default_params(; γ::Real = 1.0, λ::Real = 1.0, n0::Real = 1.45,
    ar::Real = 2π * 200 / 780, R::Union{Nothing, Real} = nothing, L::Real = 2π,
    full_mode::Bool = true, radiation::Bool = false, ddi::Real = 1.0)
    GreenParams(γ, λ, n0, ar, R === nothing ? 1.5 * ar : R, L, full_mode, radiation, ddi)
end

# γ/ω₀ of the Rb-87 D2 line: Γ/2π = 6.065 MHz, ν₀ = ω₀/2π = 384 THz (2π cancels)
const EPS_RATIO = 6.065 / (384 * 1e6)

# Tripod F_g = 1 → F_e = 0: equal Clebsch–Gordan weight 1/3 on all three ground
# sublevels, so total vacuum rate γ = 3 × (4/3)|d₀|²/λ̄³ = 4|d₀|²/λ̄³ ⇒ |d₀|² = γλ̄³/4.
dipole(p::GreenParams) = sqrt(p.γ / 4 * p.λ^3)

"""
    guided_wavelength(mode)

The wavelength of the guided mode, `2π/k`, in `λ̄` — the period of the phase the
atoms see, not the free-space one.
"""
guided_wavelength(m::Mode) = 2π / m.k

# neighbours sit half of it apart, which is the Bragg condition
guided_half_wavelength(m::Mode) = guided_wavelength(m) / 2

# no conjugation: the vectors arrive already conjugated, as in np.outer
outerprod(a, b) = a * transpose(b)

"""
Everything in `σ` that does not depend on frequency, computed once per chain.
"""
struct Kernel
    z::Vector{Float64}
    rpos::Matrix{Float64}
    rposf::Matrix{Float64}
    D1::Matrix{ComplexF64}
    D2::Matrix{ComplexF64}
    forward::Matrix{ComplexF64}
    backward::Matrix{ComplexF64}
    forward_sub::Matrix{ComplexF64}
    backward_sub::Matrix{ComplexF64}
    d2::Float64
end

function kernel(p::GreenParams, m::Mode, ch::Chain)
    isapprox(ch.k, m.k) || throw(ArgumentError("chain was built for k=$(ch.k), mode is k=$(m.k)"))
    isapprox(p.n0, m.n) || throw(ArgumentError("params has n0=$(p.n0), mode has n=$(m.n)"))
    isapprox(p.ar, m.ar) || throw(ArgumentError("params has ar=$(p.ar), mode has ar=$(m.ar)"))
    zs = ch.k .* ch.z
    n = length(zs)
    rpos = abs.(zs .- zs')
    rposf = rpos ./ m.k      # the same distances back in λ̄ (k₀ Δz), for the free-space part
    eye = Matrix{ComplexF64}(I, n, n)
    if p.radiation
        # Retarded free-space dyadic Green's function (e^{-iωt} convention, rposf = k₀|Δz|):
        # both D1 and D2 carry exp(+i k₀ r) so the 1/r² imaginary singularity cancels and
        # Im(D1) = Im(D1 + D2) → -2/3 as r → 0 (giving d₀² Im → -(γ/3)/2 per channel).
        D1 = ((p.ddi .- im .* rposf .- rposf .^ 2) ./ ((rposf .+ eye) .^ 3)) .* exp.(im .* rposf) .* (1 .- eye)
        D2 = -((3 * p.ddi .- 3im .* rposf .- rposf .^ 2) ./ ((rposf .+ eye) .^ 3)) .* exp.(im .* rposf) .* (1 .- eye)
    else
        D1 = zeros(ComplexF64, n, n)
        D2 = zeros(ComplexF64, n, n)
    end
    em = -field(m, Val(:E), p.R)
    ep = p.full_mode ? -field(m, Val(:dE), p.R) : zero(em)
    ez = p.full_mode ? field(m, Val(:Ez), p.R) : zero(em)
    forward = outerprod([em, ez, ep], conj([-em, ez, -ep])) +
              outerprod(conj([-ep, ez, -em]), [ep, ez, em])
    backward = outerprod([-em, ez, -ep], conj([em, ez, ep])) +
               outerprod(conj([ep, ez, em]), [-ep, ez, -em])
    forward_sub = outerprod([em, ez, ep], conj([-em, 0, 0])) +
                  outerprod(conj([-ep, ez, -em]), [0, 0, em])
    backward_sub = outerprod([-em, ez, -ep], conj([em, 0, 0])) +
                   outerprod(conj([ep, ez, em]), [0, 0, -em])
    Kernel(zs, rpos, rposf, D1, D2, forward, backward, forward_sub, backward_sub,
        dipole(p)^2)
end

_guided_propagator(k::Kernel, m::Mode, ω::Float64) =
    2im * π .* exp.(im .* (1 .+ m.vp / m.vg .* EPS_RATIO .* ω) .* k.rpos) ./ m.vg

_sub_propagator(p::GreenParams, k::Kernel) = p.radiation ?
    -2im * π .* exp.(im .* k.rposf) .* (k.rpos .< p.L) : zeros(ComplexF64, size(k.rpos))

"""
    sigma_blocks(p, mode, chain, ω)

`(n, n, 3, 3)` atomic blocks for a chain of `n` atoms at frequency `ω`.
"""
function sigma_blocks(p::GreenParams, m::Mode, ch::Chain, ω::Real)
    k = kernel(p, m, ch)
    _sigma(k, p, m, Float64(ω))
end

function _sigma(k::Kernel, p::GreenParams, m::Mode, ω::Float64)
    n = length(k.z)
    Dz = _guided_propagator(k, m, ω)
    DzSub = _sub_propagator(p, k)
    σ = zeros(ComplexF64, n, n, 3, 3)
    for j in 1:n, i in 1:n
        i == j && continue
        ahead = k.z[i] < k.z[j]
        T = ahead ? k.forward : k.backward
        S = ahead ? k.forward_sub : k.backward_sub
        c1 = Dz[i, j]
        c2 = DzSub[i, j]
        for b in 1:3, a in 1:3
            σ[i, j, a, b] = (T[a, b] * c1 - S[a, b] * c2) * k.d2
        end
        if p.radiation
            σ[i, j, 1, 1] += k.d2 * k.D1[i, j]
            σ[i, j, 2, 2] += k.d2 * (k.D1[i, j] + k.D2[i, j])
            σ[i, j, 3, 3] += k.d2 * k.D1[i, j]
        end
    end
    σ
end

"""
    supermatrix(p, mode, chain, ω; basis=:elastic)

Coupling matrix `V` of the Dyson equation, zero on the diagonal, over one of two
bases:

* `:elastic` — one state per atom, `|e_i⟩`, `dim = n`. Only the diagonal
  `σ⁺σ⁺` element of the atomic block couples the atoms.
* `:raman` — `|e_i⟩` plus the two Raman states `|r_{i,k}⟩` of every atom pair,
  `dim = n + 2n(n-1) = O(n²)`. The elastic states keep the `σ⁺σ⁺` coupling, the
  Raman channels add `σ⁺→π` and `σ⁺→σ⁻`, so scattering out of the transport
  channel is included.

The 3×3 block is ordered `[σ⁻, π, σ⁺]` (the order the 2020 sources build it in),
so its `[3,3]` element — the one the elastic states are coupled through — is
`σ⁺σ⁺`. That is the transport channel: `σ→σ`. The two remaining columns are the
Raman channels, which only the `:raman` basis uses; there are no `σ` levels in
the excited manifold, one excited level sits above the three ground ones.
"""
function supermatrix(p::GreenParams, m::Mode, ch::Chain, ω::Real; basis::Symbol = :elastic)
    k = kernel(p, m, ch)
    σ = _sigma(k, p, m, Float64(ω))
    basis === :elastic && return _elastic_matrix(σ, length(ch))
    basis === :raman && return _raman_matrix(σ, length(ch))
    throw(ArgumentError("unknown basis $basis, expected :elastic or :raman"))
end

function _elastic_matrix(σ, na)
    V = Matrix{ComplexF64}(undef, na, na)
    for j in 1:na, i in 1:na
        V[i, j] = i == j ? 0.0 + 0.0im : σ[i, j, 3, 3]
    end
    V
end

function _raman_matrix(σ, na)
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
                sr = na + 2 * (na - 1) * (initial - 1) + 2 * (s - 1) + 1
                ne = s + (s >= initial ? 1 : 0)
                pushblock!(initial, ne, σ[initial, ne, 3, 3])
                pushblock!(initial, sr, σ[initial, ne, 3, 1])
                pushblock!(initial, sr + 1, σ[initial, ne, 3, 2])
            end
        else
            rel = initial - na - 1
            kk = rel ÷ (2 * (na - 1))
            ni = (rel % (2 * (na - 1))) ÷ 2
            gk = (rel % (2 * (na - 1))) % 2
            ni += (ni >= kk ? 1 : 0)
            for s in 1:(na - 1)
                ne = s + (s - 1 >= kk ? 1 : 0)
                sr = na + 2 * (na - 1) * kk + 2 * (s - 1) + gk + 1
                sr == initial && continue
                pushblock!(initial, sr, σ[ni + 1, ne, 3, 3])
            end
            s = ni < kk ? kk - 1 : kk
            sr = na + 2 * (na - 1) * ni + 2 * s + 1
            pushblock!(initial, kk + 1, σ[ni + 1, kk + 1, gk + 1, 3])
            pushblock!(initial, sr, σ[ni + 1, kk + 1, gk + 1, 1])
            pushblock!(initial, sr + 1, σ[ni + 1, kk + 1, gk + 1, 2])
        end
    end
    sparse(rows, cols, vals, dim, dim)
end
