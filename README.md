# NovelNanofiber

**Partially restored code for** [*Single collective excitation of an atomic array
trapped along a waveguide: a study of cooperative emission for different atomic
chain configurations*](https://arxiv.org/abs/2101.05398) — V. A. Pivovarov,
L. V. Gerasimov, J. Berroir, T. Ray, J. Laurat, A. Urvoy, D. V. Kupriyanov,
[Phys. Rev. A 103, 043716 (2021)](https://doi.org/10.1103/PhysRevA.103.043716).

The 2020 sources in this repository had drifted from the version that produced
the figures: the single-atom decay had lost the Purcell factor, the basis flag
was dead, and the state normalisation was off. This Julia rewrite was
reconstructed from them **with an AI assistant**, keeping the physics and
pinning the numbers to the 2020 output — `k`, `v_g`, the field at the chain
radius, `γ_wg` and the Raman coupling matrix are compared against it in the test
suite (`test/reference/`, `REF_*` constants). Treat it as a working restoration,
not as the authors' original code; where the two disagree, the paper decides.

Collective decay of atom chains near a nanofiber: the guided HE₁₁ mode, the
Dyson-resummed inter-atomic interaction, and the spectrum-to-time map.

Units: `ħ = c = 1`, frequencies in units of the atomic frequency `ω₀ = 1`,
lengths in reduced wavelengths `λ̄`, time in `1/ω₀`. The free-space decay rate is
`γ = 1`; the rate including the guided mode is `γ_wg ≈ 1.045` and is computed
from the mode, not assumed.

## Model

For a chain of atoms with excitation amplitudes `ψ₀` the response at frequency
`ω` is

```
ψ(ω) = ( (ω₀ - ω - i γ_wg/2) I + V(ω) )⁻¹ ψ₀
```

* `V(ω)` is the inter-atomic coupling: the guided-mode propagator
  `2πi exp(i(1 + v_p/v_g · ωγ/ω₀) k|z_i - z_j|)/v_g` folded into the 3×3 atomic
  blocks, plus the free-space Green's function when `radiation = true`.
* `V` is zero on the diagonal. A single atom's own decay `γ_wg/2` lives in the
  resolvent and nowhere else, so it is never counted twice.
* `γ_wg = 1 + 8π d₀₀² ((1/v_g - 1)(|E|² + |dE|² + |Ez|²) + |Ez|²)` at the
  chain radius, with the field of the mode normalised so `∫ ε(r)|E|² dS = 1`.

Two bases are available:

| `basis`    | states per atom | `dim`          | block that couples              |
|------------|-----------------|----------------|---------------------------------|
| `:elastic` | one, `|e_i⟩`    | `n`            | `σ⁺σ⁺`                          |
| `:raman`   | `1 + 2(n-1)`    | `n + 2n(n-1)`  | `σ⁺σ⁺` plus `σ⁺→π`, `σ⁺→σ⁻`     |

`:elastic` is the model the superradiant mode develops through and it is what
the `journal/…_elastic_propagator` run uses. `:raman` adds the two Raman states
of every atom pair; on 3- and 5-atom chains it moves the population trace by
`≈1e-4` and the decay rate in the fourth digit, i.e. it is a correction, not the
leading physics.

## The physics

**Tripod atoms.** Each atom has three ground sublevels — the Zeeman states
`m = -1, 0, +1` — and one excited level, and all atoms are prepared in `m = +1`
(spin along the fiber). The guided mode is HE₁₁ with azimuthal index `m = ±1`,
so a single mode overlaps several transitions at once and its `e^{iφ}` profile
is what makes the coupling directional.

**Which transition carries the excitation.** Not ππ. The transport goes through
a `σ→π` transition, and its sign is opposite to the mode's azimuthal index: the
total angular momentum has to be conserved, so a mode with `m = +1` drives the
`Δm = -1` transition. In the 3×3 block, ordered `[σ⁻, π, σ⁺]`, the diagonal the
2020 code couples the elastic states through is `σ⁺σ⁺` while its comment calls it
"Rayleigh" — a place where the code and the paper read differently.

**Bragg and superradiance.** With the atoms spaced by a multiple of half the
guided wavelength every atom emits into the mode in phase, so the collective
rate grows as `N·γ_1D` while the leakage into free space stays `γ′ < γ`. That is
why the decay is fast at the start (the projection on the superradiant mode) and
slow in the tail (the subradiant states, which only leak into free space).

**The chain as a mirror.** The same chain without excitation reflects the guided
field, but `r(ω) → 1` only inside a narrow window around resonance. Two such
atomic mirrors around an excited segment form a resonator: the excitation swaps
between the segments, the population oscillates, and the system maps onto cavity
QED — an atom in a parabolic mirror, whose reflectivity is frequency-dependent
and whose photon lifetime does not actually grow, because an atomic mirror is
not a classical one.

**Breaking the symmetry.** Shifting the spacing at the boundary from `λ/2` to
`λ/4` kills the global superradiant mode: each segment keeps its own, and what
is left is the exchange between them. Disorder in the mirrors turns them into
absorbers instead, and the emission becomes directional — that is the
one-sided case.

Time domain:

```
ψ(t) = (dω / 2π) Σ_ω e^{-iωt} ψ(ω)
```

which for one atom is `i e^{-iω₀t - γt/2} Θ(t)`, i.e. `|ψ(t)|² = e^{-γ_wg t}`.
The `dω` is carried explicitly: without it the numbers scale with the grid.

## Usage

```julia
using NovelNanofiber

mode = guided_mode()                  # k, vg, field profile at ω = 1, n = 1.45, a = 2π·200/780
params = default_params()             # γ = 1, atoms at 1.5a, radiation modes off
γ_wg = gamma_wg(mode, params.R)       # 1.0449775…

for sc in scenarios(; n = 100)        # the six configurations of the 2020 run
    tr = propagator_trace(params, mode, sc.chain, range(-1, 8; length = 2000))
end
```

Two ways to reach the time domain:

* `propagator_trace` — `ψ(t) = i e^{-iHt}ψ₀ Θ(t)` with `H = (ω₀ - iγ_wg/2)I + V(ω₀)`.
  One eigendecomposition, no frequency grid, no artefacts: `P(0) = 1` and
  nothing rings. This is the Markovian regime.
* `spectrum` + `temporal_trace` — the frequency sweep of the paper's Eq. (10),
  which keeps the full `V(ω)` and is what the non-Markovian regime needs. It
  carries the truncation artefact described below.

## Journal

`journal/` holds the calculations, one directory per run:

```
journal/2026-12-13_235136_n100_elastic_propagator/
    meta.toml          parameters, seed, method, Julia version
    *.csv              the six traces — regenerated, not committed

journal/2026-12-13_235204_n5_raman_propagator/    same six, smaller blocks, Raman included
```

`*.csv` is git-ignored: the traces are 200 KB per scenario and rebuild in
seconds from `meta.toml`.

Regenerate with

```
julia --project=. scripts/run_journal.jl                          # n = 100, elastic, propagator
julia --project=. scripts/run_journal.jl --basis raman --n 5       # n + 2n(n-1) states
julia --project=. scripts/run_journal.jl --method spectrum         # the 2020 frequency sweep
```

A run is reproducible from its `meta.toml`: the seed fixes the randomly placed
absorbers, and every grid parameter is recorded.

## Tests

```
julia --project=. -e 'using Pkg; Pkg.test()'
```

The suite is anchored on values from the 2020 run (`k`, `v_g`, the field
components at the chain radius, `γ_wg`, the inter-atomic block) and on identities
that need no reference: the single-atom response is `1/(ω₀ - ω - iγ_wg/2)` to
machine precision, its linewidth is `γ_wg` and not `γ`, the state stays
normalised (`|ψ|² = e^{-γ_wg t}`), the coupling matrix has a zero diagonal, a
population away from `t = 0` does not exceed 1, and the journal round-trips.

## Differences from the Python version

The physics is the same; these are the places where the code and the intended
equations had drifted apart.

* **`γ_wg` reaches the resolvent.** The rate was computed inside `sigma_matrix`,
  written onto the `σ` diagonal, and dropped when `super_matrix_*` reset that
  diagonal to `1.`, so every single atom decayed at exactly `γ = 1` and the
  fiber had no effect on it. The rate is now a function of the mode and enters
  as `γ_wg/2`, with the `σ` diagonal left at zero.
* **`σ` diagonal is zero by construction**, not a placeholder that a later step
  has to remember to undo.
* **State normalisation** divides by `√Σ|c|²` instead of `Σ|c|²`, so a chain of
  `n` atoms starts with total population 1 instead of `1/n`.
* **The time transform** carries `dω/2π`; without it the output scaled with the
  number of frequency points.
* **The mode constants are computed, never carried.** `k` solves the
  characteristic equation by bisection; `v_g = -(∂F/∂k)/(∂F/∂ω)` comes from
  forward-mode AD on the same equation — the derivative sympy produced in 2020,
  without the Python dependency and without the silent fallback to hard-coded
  `k = 1.0951…, v_g = 0.7019…` when sympy was missing. `γ_wg` follows from the
  mode. None of the three is an input: they come out of `(ω, n, a, R)` at the
  start of every run, and `meta.toml` records the geometry that produced them
  rather than the numbers themselves. The 2020 values survive only as test
  anchors (`REF_K`, `REF_VG`, `REF_GAMMA_WG`).
* **The random absorbers are seeded**, so a run is reproducible.
* **Both bases are selectable.** The 2020 code always built the `n + 2n(n-1)`
  matrix and never read its `SINGLE_RAMAN` flag, so the single-Raman mode it
  named could not be reached; now `basis = :elastic` (`n`) and
  `basis = :raman` (`n + 2n(n-1)`) are explicit, and the Raman matrix is checked
  entry by entry against the 2020 output (`test/reference/`).
* **Dead code removed**: the unused `Fourier`/`efficiency`/`gmode`/`wrap_bypass`
  paths, the `solver='1'/'2'` branches that fell through to `NameError`, and the
  `zpos[0] - zpos[-1] > 1e4` branch that could never be true.

## The `P > 1` artefact at `t = 0`

The frequency-grid route shows a population above 1 right after the excitation:
`P ≈ 1.18` at `t ≈ 0.002` on a 100-atom chain, and `P(0) = 0.25` instead of 1.
It is not a normalisation error and it does not depend on the resolution —
measured, `f_max = 400` and `dω = 0.4, 0.1, 0.025` all give `P_max = 1.1776`
(the last digit moves), and a *single* atom shows it just the same:

| `f_max` | 100   | 400   | 1600  |
|---------|-------|-------|-------|
| `P_max` | 1.016 | 1.138 | 1.174 |

The cause is the transform, not the physics. The exact amplitude
`ψ(t) = i e^{-iHt}ψ₀ Θ(t)` jumps at `t = 0`, and a truncated Fourier integral of
a function with a jump converges to it with the Gibbs overshoot (≈9% in height,
width `≈ 1/f_max`), which is why a wider window narrows the spike without
lowering it and why `dω` does nothing at all. The `0.25` at `t = 0` is the other
face of the same discontinuity: the integral picks up half the jump.

**It is cured by smoothing the spectrum.** Cutting the spectrum at `±f_max` with
a hard edge is what produces the ringing; multiplying it by a window that goes to
zero there removes it. Same run, same grid, single atom:

| window   | `P_max` | `P(0.1)` |
|----------|---------|----------|
| `:none`  | 1.178   | 0.911    |
| `:tukey` | 1.153   | 0.901    |
| `:hann`  | 0.997   | 0.901    |
| `:gauss` | 0.983   | 0.902    |

The switch is `inverse_fourier(ψ, freqs, t; window = :hann)`, or
`run_scenario(...; window = :hann)`, or `--window hann` on the journal script.
`:hann` and `:gauss` remove the overshoot and leave the trace about 1% away from
the unsmoothed one outside the jump. What smoothing does not do is restore the
half jump at `t = 0` — that value belongs to the truncation itself.

If the region at `t = 0` matters, the transform can also be done by residues,
since the response is a sum of simple poles:

```
ψ(t) = i e^{-iHt} ψ₀ Θ(t),     H = (ω₀ - i γ_wg/2) I + V(ω₀)
```

[`propagator_trace`](@ref) does that: one eigendecomposition, `P(0) = 1`, no
ringing, and it agrees with the grid route away from `t = 0` to `6e-3` on the
trace and to the fourth digit on the decay rate. It takes the coupling at `ω₀`,
i.e. the Markovian regime; where the `ω`-dependence of `V` (retardation) matters,
the grid route stays the general method.

## Other known artefacts

* `dω` has to resolve the collective linewidths even when only the shape matters.
  `nof = 4000` on `±400` gives `dω = 0.2`, which is right for the 100-atom blocks
  used here; for wider chains check that the trace stops moving when `nof` is
  doubled.
* `left_pulse` and `right_pulse` are overlaps with normalised plane waves
  `exp(∓2πi z)/√n`, so they are bounded by 1, but at half-wavelength spacing
  `L = ±R` and they are not orthogonal — their sum is not a probability.
