# NovelNanofiber

Collective decay of atom chains near a nanofiber: the guided HE₁₁ mode, the
Dyson-resummed inter-atomic interaction, and the spectrum-to-time map. Julia
rewrite of the 2020 Python calculation.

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
    tr = run_scenario(params, mode, sc; t = range(-1, 8; length = 2000),
                      nof = 4000, f_max = 400, basis = :elastic)
end
```

## Journal

`journal/` holds the calculations, one directory per run:

```
journal/2026-12-13_225558_n100_elastic/
    meta.toml          parameters, seed, Julia version
    dicke.csv          t, population, initial_overlap, inplace, left_pulse, right_pulse
    collective.csv
    single_defect.csv
    two_defects.csv
    absorb_one_side.csv
    absorb_env.csv

journal/2026-12-13_233406_n5_raman/      same six, smaller blocks, Raman included
```

Regenerate with

```
julia --project=. scripts/run_journal.jl                       # n = 100, elastic, 4000 frequencies, ±400
julia --project=. scripts/run_journal.jl --basis raman --n 5    # n + 2n(n-1) states
julia --project=. scripts/run_journal.jl --n 20                 # quicker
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

## Known artefacts

* The finite frequency window turns the step at `t = 0` into a half jump
  (`|ψ(0)|² = 1/4`) and rings around it: on a 100-atom chain a single point at
  `t ≈ 0.01` overshoots to 1.13. By `t = 0.1` the trace is physical.
* `dω` has to resolve the collective linewidths. `nof = 4000` on `±400` gives
  `dω = 0.2`, which is right for the 100-atom blocks used here; for wider chains
  check that the trace stops moving when `nof` is doubled.
