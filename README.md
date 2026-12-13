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

| `basis`    | states per atom | `dim`          | channels                       |
|------------|-----------------|----------------|--------------------------------|
| `:elastic` | one, `|e_i⟩`    | `n`            | Rayleigh (ππ)                  |
| `:raman`   | `1 + 2(n-1)`    | `n + 2n(n-1)`  | Rayleigh + two Raman (πσ±)     |

`:elastic` is the model the superradiant mode develops through — the paper notes
that the Raman channel carries a negligible probability — and it is what the
`journal/…_n100_elastic` run uses. `:raman` adds the two Raman states of every
atom pair, so scattering out of the Rayleigh channel is included; on 3- and
5-atom chains it moves the population trace by `≈1e-4` and the decay rate in the
fourth digit, i.e. it is a correction, not the leading physics.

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
* **No sympy fallback.** The propagation constant is found by bisection and the
  group velocity by implicit differentiation of the same characteristic
  equation, so there is no silent switch to hard-coded constants when sympy is
  missing.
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

The fix is to not integrate over a grid at all. The response is a sum of simple
poles, so the transform can be done by residues:

```
ψ(t) = i e^{-iHt} ψ₀ Θ(t),     H = (ω₀ - i γ_wg/2) I + V(ω₀)
```

[`propagator_trace`](@ref) does exactly this — one eigendecomposition, `P(0) = 1`,
no ringing, and it agrees with the grid route away from `t = 0` to `6e-3` on the
trace and to the fourth digit on the decay rate. It assumes the coupling at `ω₀`,
i.e. the Markovian regime; for long arrays where the `ω`-dependence of `V`
(retardation) matters, the grid route stays the general method, and its
`t ≲ 0.05` region should be read as the artefact.

## Other known artefacts

* `dω` has to resolve the collective linewidths even when only the shape matters.
  `nof = 4000` on `±400` gives `dω = 0.2`, which is right for the 100-atom blocks
  used here; for wider chains check that the trace stops moving when `nof` is
  doubled.
* `left_pulse` and `right_pulse` are overlaps with normalised plane waves
  `exp(∓2πi z)/√n`, so they are bounded by 1, but at half-wavelength spacing
  `L = ±R` and they are not orthogonal — their sum is not a probability.
