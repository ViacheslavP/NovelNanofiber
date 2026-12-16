# NovelNanofiber

[![CI](https://github.com/ViacheslavP/NovelNanofiber/actions/workflows/ci.yml/badge.svg?branch=julia-rewrite)](https://github.com/ViacheslavP/NovelNanofiber/actions/workflows/ci.yml)

**Partially restored code for** [*Single collective excitation of an atomic array
trapped along a waveguide: a study of cooperative emission for different atomic
chain configurations*](https://arxiv.org/abs/2101.05398) — V. A. Pivovarov,
L. V. Gerasimov, J. Berroir, T. Ray, J. Laurat, A. Urvoy, D. V. Kupriyanov,
[Phys. Rev. A 103, 043716 (2021)](https://doi.org/10.1103/PhysRevA.103.043716).

The 2020 sources in this repository had drifted from the version that produced
the figures: the single-atom decay had lost the Purcell factor, a basis flag was
dead, and the state normalisation was off. This Julia rewrite was reconstructed
from them **with an AI assistant**, keeping the physics and pinning the numbers to
the 2020 output — `k`, `v_g`, the field at the chain radius, `γ_wg` and the Raman
coupling matrix are compared against it in the test suite (`test/reference/`,
`REF_*` constants). Treat it as a working restoration, not as the authors'
original code; where the two disagree, the paper decides.

Collective decay of atom chains near a nanofiber: the guided HE₁₁ mode, the
Dyson-resummed inter-atomic interaction, and the spectrum-to-time map.

## Units

* `ħ = c = 1`; lengths in the **free-space reduced wavelength** `λ̄ = λ₀/2π`
  (`z`, `d`, `gap`, the fiber radius `a` and the chain radius `R`).
* The atoms sit **half a guided wavelength** apart: `λ_wg = 2π/k` is the mode's
  wavelength (not the free-space one), `d = λ_wg/2 = π/k`, and `k` (1/λ̄) is its
  wave number. That is the Bragg condition, and the guided phase between
  neighbours is `k d = π` exactly. Every scenario is built on that lattice and a
  test checks it.
* Frequencies in the Dyson resolvent (`resolvent`, `spectrum`) are **detunings**
  from the atomic resonance in units of `γ = 1`, `ω = ω_photon - ω₀`: zero is
  the resonance. The Lamb shift of the transition (free space plus waveguide) is
  not computed here, so no extra term appears in the denominator. By contrast,
  `guided_mode(; ω = 1.0)` takes the carrier optical frequency in units of
  `ω₀ = 1`.
* Time is in `1/γ`, the free-space decay rate being `γ = 1`. The rate including
  the guided mode is `γ_wg ≈ 1.045` and is computed from the mode, not assumed.

## Model

For a chain of atoms with excitation amplitudes `ψ₀` the response at detuning
`ω` is

```
ψ(ω) = ( (-ω - i γ_wg/2) I + V(ω) )⁻¹ ψ₀
```

* `V(ω)` is the inter-atomic coupling: the guided-mode propagator
  `2πi exp(i(1 + (v_p/v_g)(γ/ω₀)ω) k|z_i - z_j|)/v_g` folded into the 3×3 atomic
  blocks, plus the free-space Green's function when `radiation = true`.
* `V` is zero on the diagonal. A single atom's own decay `γ_wg/2` lives in the
  resolvent and nowhere else, so it is never counted twice.
* `γ_wg = γ + 8π d₀₀² ((1/v_g - 1)(|E|² + |dE|² + |Ez|²) + |Ez|²)` at the chain
  radius, with `d₀₀² = γλ³/4` and the field of the mode normalised so
  `∫ ε(r)|E|² dS = 1`.

Two bases are available:

| `basis`    | states per atom | `dim`          | transitions that couple        |
|------------|-----------------|----------------|--------------------------------|
| `:elastic` | one, `|e_i⟩`    | `n`            | `σ→σ`                          |
| `:raman`   | `1 + 2(n-1)`    | `n + 2n(n-1)`  | `σ→σ` plus the two Raman ones  |

`:elastic` is the model the superradiant mode develops through, and it is the one
behind Fig. 2 — the Raman basis was not used for the figures. `:raman` adds the
single-Raman states (at most one atom in a Raman ground sublevel, two choices
per atom pair); on 3- and 5-atom chains it moves the population trace by
`≈1e-4` and the decay rate in the fourth digit, i.e. it is a correction, not the
leading physics.

## The physics

**Tripod atoms.** Each atom has three ground sublevels — the Zeeman states
`m = -1, 0, +1` — and a single excited level above them (there are no `σ`
sublevels in the excited manifold); all atoms are prepared in `m = +1`, spin
along the fiber. The guided mode is HE₁₁ with azimuthal index `m = ±1`, so one
mode overlaps several transitions at once and its `e^{iφ}` profile is what makes
the coupling directional.

**Which transition carries the excitation.** `σ→σ`. The 3×3 block is ordered
`[σ⁻, π, σ⁺]` and the elastic states are coupled through its diagonal `σ⁺σ⁺`
element; the 2020 comment calls this "Rayleigh", which is the same channel. The
two remaining columns are the Raman channels that the `:raman` basis adds.

**Bragg and superradiance.** With the atoms spaced by half the guided wavelength
every atom emits into the mode in phase, so the collective rate grows as
`N·γ_1D` while the leakage into free space stays `γ′ < γ`. That is why the decay
is fast at the start (the projection on the superradiant mode) and slow in the
tail (the subradiant states, which only leak into free space).

**The chain as a mirror.** The same chain without excitation reflects the guided
field, but `r(ω) → 1` only inside a narrow window around resonance. Two such
atomic mirrors around an excited segment form a resonator: the excitation swaps
between the segments, the population oscillates, and the system maps onto cavity
QED — an atom in a parabolic mirror, whose reflectivity is frequency-dependent
and whose photon lifetime does not actually grow, because an atomic mirror is not
a classical one.

**Breaking the symmetry.** Shifting the spacing at the boundary from `λ/2` to
`λ/4` kills the global superradiant mode: each segment keeps its own, and what is
left is the exchange between them. Disorder in the mirrors turns them into
absorbers instead, and the emission becomes directional — that is the one-sided
case.

Time domain:

```
ψ(t) = (dω / 2π) Σ_ω e^{-iωt} ψ(ω)
```

which for one atom is `i e^{-γt/2} Θ(t)`, i.e. `|ψ(t)|² = e^{-γ_wg t}` — the
transform carries `dω/2π` explicitly.

## Usage

```julia
using NovelNanofiber

mode = guided_mode()                  # k, vg, field profile at ω = 1, n = 1.45, a = 2π·200/780
params = default_params(mode)         # γ = 1, atoms at 1.5a, radiation modes off, inherits mode geometry
γ_wg = gamma_wg(mode, params.R)       # 1.0449775…
d = guided_half_wavelength(mode)      # π/k: the Bragg spacing

for sc in scenarios(; n = 100, mode = mode)     # the six configurations of the 2020 run
    tr = propagator_trace(params, mode, sc.chain, range(-1, 8; length = 2000))
end
```

Two ways to reach the time domain:

* `propagator_trace` — `ψ(t) = i e^{-iHt}ψ₀ Θ(t)` with `H = (-iγ_wg/2)I + V(0)`.
  One eigendecomposition, no frequency grid, no artefacts: `P(0) = 1` and
  nothing rings. This is the Markovian regime.
* `spectrum` + `temporal_trace` — the frequency sweep of the paper's Eq. (10),
  which keeps the full `V(ω)` and is what the non-Markovian regime needs. It
  carries the truncation artefact described below.

Observables: `population` (`Σ|ψ_i|²`), `initial` (`|⟨ψ₀|ψ⟩|²`), `inplace` (the
population left in the segment that was excited, `1` at `t = 0`, including
Raman states whose excited atom sits in that segment), and `left` /
`right` (overlaps with the normalised counter-propagating plane waves, projected
onto the elastic subspace).

On an NVIDIA GPU machine with `CUDA.jl` installed, pass `backend = GPUBackend()`
to offload frequency-sweep matrix assembly, batched LU inversion, and Fourier
transforms to CUDA. The original `.cu` matrix-inversion kernels have been
rewritten in pure Julia (`ext/NovelNanofiberCUDAExt.jl`, compiled via `CUDA.jl`
with no `.c`/`.cu` files or `nvcc` build step):

```julia
using CUDA, NovelNanofiber

tr = run_scenario(params, mode, sc; t = range(-1, 8; length = 2000),
    nof = 4000, f_max = 400, window = :hann, backend = GPUBackend(batch_size = 64))
```

## Architecture

The package is split by single responsibility, with open/closed dispatch seams
rather than runtime flag chains:

* `src/chains.jl` — [`Chain`](@ref) geometry and normalised initial amplitudes
  (carrying the wave number `k` they were built for).
* `src/bases.jl` — [`AbstractBasis`](@ref) hierarchy (`ElasticBasis`,
  `RamanBasis`) centralising `basisdim`, supermatrix assembly, and
  excited-segment projection; new bases plug in by subtyping `AbstractBasis`.
* `src/mode.jl` — HE₁₁ waveguide solver (`guided_mode`, `field`, `gamma_wg`,
  `guided_wavelength`, `guided_half_wavelength`).
* `src/green.jl` — `GreenParams` (validated and constructible from a `Mode` via
  `default_params(mode)`), cached frequency-independent `Kernel`, dyadic blocks
  `sigma_blocks`, and `supermatrix`.
* `src/backends.jl` & `ext/NovelNanofiberCUDAExt.jl` — [`AbstractBackend`](@ref)
  abstraction (`CPUBackend`, `GPUBackend`). `CUDA` is a weak dependency, so CPU
  installs and CI carry zero GPU overhead; on an NVIDIA GPU machine, loading
  `using CUDA` activates a `@cuda` resolvent-batch assembly kernel, batched
  cuBLAS LU inversion (`getrf_strided_batched!` + pivot kernel + `trsm_batched!`)
  for `:elastic`, cuSOLVER sparse QR for `:raman`, and GPU-accelerated `inverse_fourier`.
* `src/solvers.jl` — Dyson `resolvent` and frequency-grid `spectrum` sweep
  reusing a single `Kernel` over any [`AbstractBackend`](@ref).
* `src/temporal.jl` — `Val`-dispatched spectral windows, `inverse_fourier`,
  `observables`, `temporal_trace`, and residue `propagator_trace`.
* `src/scenarios.jl` & `src/journal.jl` — the six paper configurations and
  reproducible `meta.toml` + CSV journal writer.

## Journal

`journal/` holds the calculations, one directory per run:

```
journal/<timestamp>_n<block>_<basis>_<method>/
    meta.toml    the inputs of the run: date, commit, package version, Julia
                 version, seed, block size, spacing, basis, method, window,
                 geometry (fiber radius, index, chain radius), γ, λ, full_mode,
                 radiation, ddi, mode cutoff
    *.csv        the six traces — regenerated, not committed
```

`*.csv` is git-ignored: 200 KB per scenario, rebuilt in seconds from `meta.toml`.
Derived numbers (`k`, `v_g`, `γ_wg`) are deliberately not recorded there — they
are outputs of the geometry above.

Regenerate with

```
julia --project=. scripts/run_journal.jl                          # n = 100, elastic, propagator
julia --project=. scripts/run_journal.jl --basis raman --n 5       # n + 2n(n-1) states
julia --project=. scripts/run_journal.jl --method spectrum         # the 2020 frequency sweep
```

## Tests

```
julia --project=. -e 'using Pkg; Pkg.test()'
```

The suite is anchored on values from the 2020 run (`k`, `v_g`, the field
components at the chain radius, `γ_wg`, the whole Raman matrix entry by entry)
and on identities that need no reference: the single-atom response is
`1/(-ω - iγ_wg/2)` to machine precision, its resonance is at `ω = 0` and its
linewidth is `γ_wg`; the state stays normalised (`|ψ|² = e^{-γ_wg t}`); `inplace`
starts at 1; the coupling matrix has a zero diagonal and refuses a chain built
for another `k`; `γ_wg` scales with `γ`; a population away from `t = 0` does not
exceed 1; the journal round-trips.

## Differences from the Python version

The physics is the same; these are the places where the code and the intended
equations had drifted apart.

* **`γ_wg` reaches the resolvent.** The rate was computed inside `sigma_matrix`,
  written onto the `σ` diagonal, and dropped when `super_matrix_*` reset that
  diagonal to `1.`, so every single atom decayed at exactly `γ = 1` and the fiber
  had no effect on it. The rate is now a function of the mode and enters as
  `γ_wg/2`, with the `σ` diagonal left at zero.
* **`σ` diagonal is zero by construction**, not a placeholder that a later step
  has to remember to undo.
* **State normalisation** divides by `√Σ|c|²` instead of `Σ|c|²`, so a chain of
  `n` atoms starts with total population 1 instead of `1/n`.
* **`inplace`** is the population of the excited segment. The 2020 expression
  `Σ|c_i|²|ψ_i|²` equals `1/n` at `t = 0`, not 1, because the amplitudes of an
  `n`-atom block are `1/n` each in modulus squared.
* **Detuning axis.** The 2020 resolvent carried a `1.` on the `σ` diagonal which
  cancelled the `-1.` standing for `ω₀`, so its resonance sat at `ω = 0`. That is
  the physical convention — zero frequency is the resonance — and it is now
  explicit: no `ω₀` term appears anywhere.
* **Lengths and phases.** Positions are in `λ̄` and the guided phase is `k z`
  (the 2020 code used `2π z` and a hard-coded `1.09` in the free-space part, which
  is `k` to 0.5%). The spacing that satisfies the Bragg condition is
  `π/k`, not the bare number `0.5`.
* **The time transform** carries `dω/2π`. The 2020 `convolution2` already
  integrated over the frequency grid with `trapz`, so it had the `dω`; what it
  lacked was the constant `1/2π`.
* **The mode constants are computed, never carried.** `k` solves the
  characteristic equation by bisection; `v_g = -(∂F/∂k)/(∂F/∂ω)` comes from
  forward-mode AD on the same equation — the derivative sympy produced in 2020,
  without the Python dependency and without the silent fallback to hard-coded
  `k = 1.0951…, v_g = 0.7019…` when sympy was missing. `γ_wg` follows from the
  mode. None of the three is an input; the 2020 values survive only as test
  anchors (`REF_K`, `REF_VG`, `REF_GAMMA_WG`).
* **Phase sign in `join_chains`.** `excited_chain` ramps as `exp(-ikz)` while the
  join applied `exp(+ik·offset)`, the conjugate of what a shift by `offset`
  needs; the 2020 code had the same slip. It never showed because every block it
  was applied to had zero amplitudes, so the flip was a global phase — rebuilding
  the six scenarios before and after changes the traces by at most `1e-13`,
  i.e. roundoff. Fixed.
* **`full_mode`, not `paraxial`.** The 2020 flag was `PARAXIAL = 1` meaning *full*
  mode; the keyword is now `full_mode` and the name matches what it does.
* **The random absorbers are seeded**, so a run is reproducible.
* **Both bases are selectable, with consistent Raman sublevel mapping.** The
  2020 code defaulted to `super_matrix_small` (`n`) and only `super_matrix_ext`
  built the single-Raman `n + 2n(n-1)` matrix (with its `SINGLE_RAMAN` flag
  unread, and with the two Raman sublevels `m = -1, 0` swapped between incoming
  and outgoing transitions). Now `basis = :elastic` (`n`) and `basis = :raman`
  (`n + 2n(n-1)`, single-Raman subspace) are explicit, reciprocity `|V| = |Vᵀ|`
  holds, and every entry matches the 2020 snapshot once that swap is undone.
* **Retarded free-space kernel (`radiation = true`) and `EPS_RATIO`.** Both
  `D1` and `D2` now carry the retarded factor `exp(+i k₀ r)` in the numerator
  (canceling the `1/r²` imaginary singularity and giving the exact isotropic
  Dicke limit `d₀² Im → -(γ/3)/2` per tripod channel), with `ddi` gating only
  the near-field `1/r³` term. `EPS_RATIO = 6.065 / 384e6` drops the stray `2π`
  from the 2020 `γ/ω₀` expression.
* **CUDA `.cu` kernels rewritten in pure Julia.** The original `.cu`
  matrix-inversion kernels are replaced by pure-Julia `@cuda` kernels and
  batched cuBLAS / cuSOLVER calls inside the optional package extension
  `ext/NovelNanofiberCUDAExt.jl` — no `.c`/`.cu` files or `nvcc` build step,
  and zero GPU dependency on CPU installs or CI.
* **Dead code removed**: the unused `Fourier`/`efficiency`/`gmode`/`wrap_bypass`
  paths, the `solver='1'/'2'` branches that fell through to `NameError`, and the
  `zpos[0] - zpos[-1] > 1e4` branch that could never be true.

## The `P > 1` artefact at `t = 0`

The frequency-grid route shows a population above 1 right after the excitation,
and `P(0) = 0.25` instead of 1. It is not a normalisation error, and it does not
depend on the frequency step — `dω = 0.4, 0.1, 0.025` on `±400` all give
`P_max = 1.1776` for one atom. The window only narrows the spike:

| `f_max` | 100    | 400    | 1600   |
|---------|--------|--------|--------|
| 1 atom  | 1.1525 | 1.1776 | 1.1844 |
| 100 atoms | 1.0163 | 1.1396 | 1.1744 |

The cause is the transform, not the physics. The exact amplitude
`ψ(t) = i e^{-iHt}ψ₀ Θ(t)` jumps at `t = 0`, and a truncated Fourier integral of
a function with a jump converges to it with the Gibbs overshoot — height almost
independent of the window, width `≈ 1/f_max`. The `0.25` at `t = 0` is the other
face of the same discontinuity: the integral picks up half the jump.

**It is cured by smoothing the spectrum.** A hard edge at `±f_max` is what rings;
a window that goes to zero there does not. Same run, same grid, single atom:

| window   | `P_max` | `P(0.1)` |
|----------|---------|----------|
| `:none`  | 1.178   | 0.911    |
| `:tukey` | 1.153   | 0.901    |
| `:hann`  | 0.997   | 0.901    |
| `:gauss` | 0.983   | 0.902    |

The switch is `inverse_fourier(ψ, freqs, t; window = :hann)`, `run_scenario(...;
window = :hann)` or `--window hann`. `:hann` and `:gauss` remove the overshoot
and leave the trace about 1% away from the unsmoothed one outside the jump. What
smoothing does not do is restore the half jump at `t = 0`.

If the region at `t = 0` matters, the transform can also be done by residues,
since the response is a sum of simple poles:

```
ψ(t) = i e^{-iHt} ψ₀ Θ(t),     H = (-i γ_wg/2) I + V(0)
```

[`propagator_trace`](@ref) does that: one eigendecomposition, `P(0) = 1`, no
ringing, and it agrees with the grid route away from `t = 0` to `6e-3` on the
trace and to the fourth digit on the decay rate. It takes the coupling at
resonance, i.e. the Markovian regime; where the `ω`-dependence of `V`
(retardation) matters, the grid route stays the general method.

## Open questions

* **Phenomenological radiation-mode subtraction** (`radiation = true`). `D1` and
  `D2` now implement the exact retarded free-space dyadic Green's function, but
  `_sub_propagator` (hard cutoff at `k·Δz < L = 2π`) is an unvalidated
  approximation from 2020 and stays off (`radiation = false`) in all shipped runs.
* **Duplicated random absorber.** `scenarios()` constructs one random `absorber`
  and reuses it twice in `absorb_one_side` and `absorb_env` (matching 2020
  `main.py`), and random chains begin at a random `z[1] > 0` with no minimum
  inter-atomic spacing.
* **Paper-figure comparison.** The original numerical data are no longer on
  hand, so quantitative verification against the published figures of
  PRA 103, 043716 remains open.
* **Polarisation label (`σ⁺` vs `σ⁻`).** For `F_g = 1, m = +1 → F_e = 0, m_e = 0`
  the elastic transition is `Δm = -1` (`σ⁻`), while `[3,3]` is labelled `σ⁺σ⁺`
  (identical to `[1,1]` in `:elastic`).

## Other known artefacts

* `dω` has to resolve the collective linewidths. `nof = 4000` on `±400` gives
  `dω = 0.2`, which is right for the 100-atom blocks used here; for wider chains
  check that the trace stops moving when `nof` is doubled.
* `left` / `right` are overlaps with normalised plane waves `exp(∓ikz)/√n`, so
  they are bounded by 1, but at half a guided wavelength `L = ±R` and they are not
  orthogonal — their sum is not a probability.
