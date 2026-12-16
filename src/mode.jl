"""
The fundamental guided mode (HE₁₁) of a silica nanofiber.

The propagation constant solves the exact characteristic equation, so no
linearisation of the dispersion is involved; the group velocity follows from
the same equation by implicit differentiation. `k`, `vg` and the field profile
all come from `(ω, n, a)` alone, which is what makes a single atom's decay rate
[`gamma_wg`](@ref) depend on the fiber instead of being the vacuum value.
"""
struct Mode
    ω::Float64
    n::Float64
    ar::Float64
    k::Float64
    vg::Float64
    vp::Float64
    ha::Float64
    qa::Float64
    s::Float64
    scale::Float64
end

function _ceq(k::Real, ω::Real, n::Real, a::Real)
    ha = a * sqrt(abs(n^2 * ω^2 - k^2))
    qa = a * sqrt(abs(k^2 - ω^2))
    kd = (-besselk(0, qa) / 2 - besselk(2, qa) / 2) * qa / besselk(1, qa)
    jd = (besselj(0, ha) / 2 - besselj(2, ha) / 2) * ha / besselj(1, ha)
    (jd * (n * qa / ha)^2 + kd) * (jd * (qa / ha)^2 + kd) - ((n^2 - 1) * k * ω * a^2 / ha^2)^2
end

function _find_k(ω::Float64, n::Float64, a::Float64)
    lo, hi = ω * (1 + 1e-9), n * ω * (1 - 1e-9)
    lo < hi || throw(ArgumentError("no guided-mode window for ω=$ω, n=$n"))
    kl, kh = lo, hi
    fl = _ceq(kl, ω, n, a)
    fh = _ceq(kh, ω, n, a)
    if !(sign(fl) != sign(fh)) || !isfinite(fl) || !isfinite(fh)
        scan = range(lo, hi; length = 2000)
        kl, kh, fl, fh = lo, hi, NaN, NaN
        prev = first(scan)
        prevf = _ceq(prev, ω, n, a)
        for x in Iterators.drop(scan, 1)
            fx = _ceq(x, ω, n, a)
            if isfinite(fx) && isfinite(prevf) && sign(fx) != sign(prevf)
                kl, kh, fl, fh = prev, x, prevf, fx
                break
            end
            prev, prevf = x, fx
        end
        isfinite(fl) || throw(ArgumentError("no sign change on the guided branch (ω=$ω)"))
    end
    for _ in 1:200
        mid = (kl + kh) / 2
        (mid == kl || mid == kh) && break
        fm = _ceq(mid, ω, n, a)
        if sign(fm) == sign(fl)
            kl, fl = mid, fm
        else
            kh, fh = mid, fm
        end
    end
    (kl + kh) / 2
end

"""
    guided_mode(ω, n, a)
    guided_mode(; ω=1.0, n=1.45, a=2π*200/780)

Solve for `k`, `vg`, the normalisation and the field profile of the fundamental
mode in a fiber of radius `a` (λ̄) and index `n`. Throws when the fiber is above
the single-mode cutoff `V = 2.405`.
"""
function guided_mode(ω::Real, n::Real, a::Real)
    (isfinite(ω) && ω > 0) || throw(ArgumentError("frequency ω must be finite and positive"))
    (isfinite(n) && n > 1) || throw(ArgumentError("refractive index n must be finite and > 1"))
    (isfinite(a) && a > 0) || throw(ArgumentError("fiber radius a must be finite and positive"))
    V = ω * a * sqrt(n^2 - 1)
    V > 2.405 && throw(ArgumentError("multi-mode regime: V = $V > 2.405"))
    k = _find_k(Float64(ω), Float64(n), Float64(a))
    # v_g = dω/dk by implicit differentiation of the same characteristic equation,
    # which is what the 2020 code did with sympy; forward-mode AD gives the exact
    # derivative without a step size and without a Python dependency
    fk = ForwardDiff.derivative(x -> _ceq(x, Float64(ω), Float64(n), Float64(a)), k)
    fo = ForwardDiff.derivative(w -> _ceq(k, w, Float64(n), Float64(a)), Float64(ω))
    vg = -fk / fo
    vg > 0 || throw(ArgumentError("group velocity came out non-positive: $vg"))
    ha = a * sqrt(n^2 * ω^2 - k^2)
    qa = a * sqrt(k^2 - ω^2)
    s = _polar_mode_ratio(ha, qa)
    m = Mode(ω, n, a, k, vg, ω / k, ha, qa, s, 1.0)
    Mode(m.ω, m.n, m.ar, m.k, m.vg, m.vp, m.ha, m.qa, m.s, 1 / _field_scale(m))
end

guided_mode(; ω::Real = 1.0, n::Real = 1.45, a::Real = 2π * 200 / 780) =
    guided_mode(ω, n, a)

"""
    guided_wavelength(mode)

The wavelength of the guided mode, `2π / mode.k`, in `λ̄` — the period of the
phase the atoms see, not the free-space one.
"""
guided_wavelength(m::Mode) = 2π / m.k

"""
    guided_half_wavelength(mode)

Half the guided wavelength (`π / mode.k`, in `λ̄`): the Bragg spacing that puts
neighbouring atoms one `π` of guided phase apart.
"""
guided_half_wavelength(m::Mode) = guided_wavelength(m) / 2

function _polar_mode_ratio(ha, qa)
    (1 / qa^2 + 1 / ha^2) / (
        (-besselk(0, qa) - besselk(2, qa)) / 2 / qa / besselk(1, qa) +
        (besselj(0, ha) - besselj(2, ha)) / 2 / ha / besselj(1, ha)
    )
end

# circular (E, dE) and axial (Ez) components, unnormalised
_E_raw(m::Mode, r) = r < m.ar ?
    -m.k / 2 / m.ha * m.ar * (1 - m.s) * besselj(0, m.ha * r / m.ar) * sqrt(2) / besselj(1, m.ha) :
    -m.k / 2 / m.qa * m.ar * (1 - m.s) * besselk(0, m.qa * r / m.ar) * sqrt(2) / besselk(1, m.qa)

_dE_raw(m::Mode, r) = r < m.ar ?
    -m.k / 2 / m.ha * m.ar * (1 + m.s) * besselj(2, m.ha * r / m.ar) * sqrt(2) / besselj(1, m.ha) :
    m.k / 2 / m.qa * m.ar * (1 + m.s) * besselk(2, m.qa * r / m.ar) * sqrt(2) / besselk(1, m.qa)

_Ez_raw(m::Mode, r) = r < m.ar ?
    besselj(1, m.ha * r / m.ar) / besselj(1, m.ha) :
    besselk(1, m.qa * r / m.ar) / besselk(1, m.qa)

function _field_scale(m::Mode)
    f = r -> r * (abs2(_E_raw(m, r)) + abs2(_dE_raw(m, r)) + abs2(_Ez_raw(m, r)))
    inner = quadgk(f, 0, m.ar; rtol = 1e-12)[1]
    outer = quadgk(f, m.ar, Inf; rtol = 1e-12)[1]
    sqrt((outer + m.n^2 * inner) * 2π)
end

const _FIELD_COMPONENTS = (:E, :dE, :Ez, :Er, :Ephi)

"""
    field(mode, :E, r)

Field component of the fundamental mode at radius `r` (λ̄), normalised so that
`∫ ε(r) |E|² dS = 1`. `:E` (azimuthally uniform, `J₀/K₀`) and `:dE` (`e^{∓2iφ}`,
`J₂/K₂`) are the two circular components, `:Ez` (`e^{∓iφ}`, `J₁/K₁`) is the
axial component, and `:Er`, `:Ephi` are their radial and azimuthal (cylindrical)
combinations.
"""
field(m::Mode, ::Val{:E}, r) = im * _E_raw(m, r) * m.scale
field(m::Mode, ::Val{:dE}, r) = im * _dE_raw(m, r) * m.scale
field(m::Mode, ::Val{:Ez}, r) = _Ez_raw(m, r) * m.scale
field(m::Mode, ::Val{:Er}, r) = (field(m, Val(:E), r) - field(m, Val(:dE), r)) / sqrt(2)
field(m::Mode, ::Val{:Ephi}, r) = im * (field(m, Val(:E), r) + field(m, Val(:dE), r)) / sqrt(2)

field(m::Mode, which::Symbol, r) =
    which in _FIELD_COMPONENTS ? field(m, Val(which), r) :
    throw(ArgumentError("unknown field component $which, expected one of $(_FIELD_COMPONENTS)"))

"""
    gamma_wg(mode, R; γ=1, λ=1, full_mode=true)

Decay rate of a single atom at radius `R` in the fiber: `γ` plus the guided-mode
contribution `8π d₀₀² ((1/vg - 1)(|E|² + |dE|² + |Ez|²) + |Ez|²)` with
`d₀₀² = γλ³/4`, i.e. a few percent. This is the only place a single atom's decay
is set, and it scales with `γ` and `λ` the same way `dipole` does.

`full_mode = true` keeps `dE` and `Ez` (the full mode); `false` drops them, which
is the paraxial approximation.
"""
function gamma_wg(m::Mode, R::Real; γ::Real = 1.0, λ::Real = 1.0, full_mode::Bool = true)
    (isfinite(R) && R > 0) || throw(ArgumentError("chain radius R must be finite and positive"))
    (isfinite(γ) && γ > 0) || throw(ArgumentError("decay rate γ must be finite and positive"))
    (isfinite(λ) && λ > 0) || throw(ArgumentError("wavelength λ must be finite and positive"))
    d00sq = γ * λ^3 / 4
    em = -field(m, Val(:E), R)
    ep = full_mode ? -field(m, Val(:dE), R) : zero(em)
    ez = full_mode ? field(m, Val(:Ez), R) : zero(em)
    γ + 8 * d00sq * π * ((1 / m.vg - 1) * (abs2(em) + abs2(ep) + abs2(ez)) + abs2(ez))
end
