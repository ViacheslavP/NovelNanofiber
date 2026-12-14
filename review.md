# Project Review: Contradictions and Open Questions

This review covers the Julia rewrite (`src/`, `test/`, `scripts/`, `journal/`, `.github/`, `README.md`) cross-checked against the original 2020 Python sources on branch `master2`.

---

## 1. Physics & Math Contradictions

1. **Frequency/time units & spurious `ω₀ = 1` pole shift**
   - [README.md](README.md#L21-L24), [src/NovelNanofiber.jl](src/NovelNanofiber.jl#L5-L7), and [journal/README.md](journal/README.md#L18) state that frequencies are in units of `ω₀ = 1`, time is in `1/ω₀`, **and** the free-space decay rate is `γ = 1`.
   - Those cannot hold simultaneously for Rb-87 (`γ/ω₀ ~ 10⁻⁸`, reflected in `EPS_RATIO` in [src/green.jl](src/green.jl#L43)). In the resolvent/time-domain code, `γ = 1`, so **time `t` is actually in units of `1/γ`** and **`ω` is detuning in units of `γ`**, whereas [src/mode.jl](src/mode.jl#L91) uses `ω = 1.0` in optical-frequency units (`ω₀`).
   - In the 2020 Python code (`master2:novelnnf/dyson_solvers.py`), `Sigma` had `1.` on the diagonal and the resolvent used `(omg - 1.) * I + Sigma`, so the `1.` canceled, leaving the pole at detuning `ω = -iγ/2` (resonance at `ω = 0`). The Julia rewrite removed the `1.` from `V` but added `ω0 = 1.0` in [src/solvers.jl](src/solvers.jl#L18-L23) and [src/temporal.jl](src/temporal.jl#L125-L130), shifting the resonance by `+1γ` (away from `ω = 0`, where `freqs = [-f_max, f_max]` is centered and where [test/test_green.jl](test/test_green.jl#L5) evaluates `V(0)`).

2. **Length units: `λ̄` (free-space reduced wavelength) vs. `λ_wg` (guided wavelength)**
   - [README.md](README.md#L22), [src/chains.jl](src/chains.jl#L2), and [src/scenarios.jl](src/scenarios.jl#L15-L17) state that `z`, `d`, and `gap` are in reduced wavelengths `λ̄`, and [README.md](README.md#L35-L37) writes the guided propagator with `k|z_i - z_j|`.
   - In the code, `a` and `R` in [src/mode.jl](src/mode.jl#L91) and [src/green.jl](src/green.jl#L37-L39) are indeed in free-space `λ̄₀ = λ₀/2π`, **but** `ch.z` is multiplied by `2π` with **no `m.k` factor** in [src/green.jl](src/green.jl#L67-L69) and [src/green.jl](src/green.jl#L95-L96). Thus `ch.z`, `d = 0.5`, and `HALF_GAP = 0.5` are actually in **guided wavelengths `λ_wg = 2π/k`**, not `λ̄`.

3. **Raman supermatrix swaps the two Raman sublevels (`m = 0` vs. `m = -1`)**
   - In `_raman_matrix` ([src/green.jl](src/green.jl#L189-L191)), transitions *into* Raman states map `sr` (`gk = 0`) to block column `2` (`π`, `m = 0`) and `sr + 1` (`gk = 1`) to block column `1` (`σ⁻`, `m = -1`).
   - Transitions *out of* Raman states ([src/green.jl](src/green.jl#L207-L209)) read `σ[..., gk + 1, 3]` (so `gk = 0` reads row `1` = `σ⁻`, and `gk = 1` reads row `2` = `π`) and write `sr` from column `1` and `sr + 1` from column `2` — the exact opposite mapping.
   - This bug was inherited from `master2:novelnnf/dyson_solvers.py` and is explicitly pinned by [test/reference/raman_supermatrix_n3.txt](test/reference/raman_supermatrix_n3.txt#L8-L9) vs. [L24](test/reference/raman_supermatrix_n3.txt#L24) and [L28](test/reference/raman_supermatrix_n3.txt#L28) (e.g., `(1,4) = +7.58e-3` real, while `(4,1) = -9.97e-3 im`).

4. **Inverted `paraxial` boolean flag**
   - In [src/mode.jl](src/mode.jl#L150-L151) and [src/green.jl](src/green.jl#L81-L82), `paraxial = true` (the default) **includes** `dE` and `Ez` (full non-paraxial mode), while `paraxial = false` drops them (the paraxial approximation). This comes from blindly porting Python's `PARAXIAL = 1  # = 0 iff paraxial, =1 iff full mode`.

5. **Broken `γ` and `λ` scaling in `gamma_wg`**
   - [src/mode.jl](src/mode.jl#L147-L153) hardcodes `1 + 8 * d00sq * π * ...` instead of `γ + ...`, and sets `d00sq = γ / 4` without `λ³`, whereas [src/green.jl](src/green.jl#L45) defines `dipole(p) = sqrt(p.γ / 4 * p.λ^3)` and [src/solvers.jl](src/solvers.jl#L21) uses `gamma_wg` directly as a rate. For any `γ != 1` or `λ != 1`, `gamma_wg` and `V` become inconsistent.

6. **Radiation-mode kernel (`radiation = true`) has multiple internal inconsistencies**
   - `rposf = rpos ./ (1.09 * 2π)` ([src/green.jl](src/green.jl#L70)) hardcodes `1.09` instead of `m.k` (`≈ 1.09518`), breaking the claim in [README.md](README.md#L178-L186) that mode constants are never hardcoded.
   - In [src/green.jl](src/green.jl#L73-L75), `D1` has `exp.(+2πi rposf)` in the numerator while `D2` puts `exp.(2πi rposf)` in the **denominator** (incoming wave `exp(-2πi rposf)`).
   - Both `D1` and `D2` mix `rposf` (in units of `λ₀`, missing `2π`) in `(1 - i rposf - rposf²)` with `2π * rposf` in the exponent.
   - `p.ddi` multiplies all three terms in Julia ([src/green.jl](src/green.jl#L73-L75)), whereas in Python (`master2:novelnnf/dyson_solvers.py`) `DDI` only gated the near-field `1/r³` term (`DDI * 1 - 1j*r - r²`).

7. **Resolvent sign convention contradicts itself across docstrings**
   - [src/NovelNanofiber.jl](src/NovelNanofiber.jl#L12) writes `ψ(ω) = (ω₀ - ω - i γ_wg/2 - Σ(ω))⁻¹ ψ₀` (`- Σ`), while [README.md](README.md#L32), [src/green.jl](src/green.jl#L12), and [src/solvers.jl](src/solvers.jl#L6) write `+ V(ω)` (which is what the code implements).

8. **Channel & atom-model labeling contradictions**
   - [README.md](README.md#L64-L69) and [src/green.jl](src/green.jl#L148-L153) state that `[3,3]` is `σ⁺σ⁺` (not `ππ`) and note a conflict with the paper's `σ→π` reading, yet [test/test_green.jl](test/test_green.jl#L12-L13) still labels `σ[1, 2, 3, 3]` as `# the inter-atomic ππ coupling`.
   - [src/chains.jl](src/chains.jl#L2) describes "two-level atoms", while [README.md](README.md#L58-L60) and `gamma_wg` describe four-level tripod atoms (`m = -1, 0, +1` ground states).

9. **Phase sign mismatch between `excited_chain` and `join_chains`**
   - [src/chains.jl](src/chains.jl#L48) builds `excited_chain` with `exp(-2πi z)`, while [src/chains.jl](src/chains.jl#L71) shifts joined blocks by `exp(+2πi offset)` (opposite sign).

10. **`inplace` observable is scaled by `1/n`**
    - [src/temporal.jl](src/temporal.jl#L70) and [src/temporal.jl](src/temporal.jl#L86) compute `Σ |c_i|² |ψ_i(t)|²` and call it "the part that never left its atom". Because `c` is unit-normalized (`|c_i|² = 1/n` on an `n`-atom excited block), `inplace(0) = 1/n` (e.g., `0.01` for `n = 100` in `dicke.csv`), rather than `1`.

---

## 2. Code, API, Test & CI Contradictions

1. **Undefined export `pulses`**
   - [src/NovelNanofiber.jl](src/NovelNanofiber.jl#L57) exports `pulses`, which is not defined anywhere in `src/` (`isdefined(NovelNanofiber, :pulses) == false`).

2. **Duplicated, unvalidated geometry fields between `GreenParams` and `Mode`**
   - `GreenParams` ([src/green.jl](src/green.jl#L17-L27)) stores `n0` and `ar`, duplicating `Mode.n` and `Mode.ar`. Neither `p.n0` nor `p.ar` is used by the solver (`p.ar` only computes default `R`), and nothing verifies they match `mode` — yet [scripts/run_journal.jl](scripts/run_journal.jl#L51) writes `params.ar` and `params.n0` to `meta.toml`.

3. **CI tests Julia 1.10 despite `Project.toml` requiring 1.11**
   - [Project.toml](Project.toml#L21) sets `julia = "1.11"`, while [.github/workflows/ci.yml](.github/workflows/ci.yml#L17) tests `["1.10", "1.11"]`.

4. **Dead CLI flags in CI and Journal workflows, plus broken usage example**
   - [.github/workflows/ci.yml](.github/workflows/ci.yml#L29) (misleadingly named `"Rerun the tests on a coarse journal run"`) and [.github/workflows/journal.yml](.github/workflows/journal.yml#L27-L28) pass `--nof` and `--fmax` to [scripts/run_journal.jl](scripts/run_journal.jl), where `--method` defaults to `propagator` ([L24](scripts/run_journal.jl#L24)) and discards `nof`/`fmax` ([L54](scripts/run_journal.jl#L54)).
   - The usage comment in [scripts/run_journal.jl](scripts/run_journal.jl#L6) shows `--n=100`, `--nof=4000`, etc., but `argval` ([L12-L17](scripts/run_journal.jl#L12-L17)) only recognizes space-separated `--n 100` and silently ignores `--n=100`.

---

## 3. Documentation & Rewrite-Claim Contradictions

1. **`left_pulse` / `right_pulse` normalization**
   - [README.md](README.md#L252-L254), [src/temporal.jl](src/temporal.jl#L71-L80), and [test/test_propagator.jl](test/test_propagator.jl#L35-L39) use unit-normalized `L, R = exp(∓2πi z)/√n` (bounded by `1`).
   - [journal/README.md](journal/README.md#L22-L26) and the `temporal_trace` docstring ([src/temporal.jl](src/temporal.jl#L99-L100)) still claim `L, R = exp(∓2πi z)` are **unnormalized** (`|L| = √n`) and scale with chain length.

2. **`field` component docstrings are swapped**
   - [src/mode.jl](src/mode.jl#L101) and [src/mode.jl](src/mode.jl#L127-L134) describe `:E, :dE` as "transverse, azimuthal" and `:Er, :Ephi` as "the two circular polarisations". In reality, `:E, :dE` are the circular components and `:Er, :Ephi` are the cylindrical (radial/azimuthal) components.

3. **`meta.toml` contents & journal directory names**
   - [journal/README.md](journal/README.md#L8-L9) says `meta.toml` records `mode constants, γ_wg`; [src/journal.jl](src/journal.jl#L11-L12) says it records `the commit`; [README.md](README.md#L184-L185) explicitly says mode constants are **not** recorded. Actual `meta.toml` files (e.g., [journal/2026-12-14_000921_n100_elastic_propagator/meta.toml](journal/2026-12-14_000921_n100_elastic_propagator/meta.toml)) record neither mode constants, nor commit hash, nor `radiation`/`paraxial`/`ddi`/`L`/`ω0`.
   - [README.md](README.md#L128-L132) cites stale timestamps (`2026-12-13_235136_...`, `2026-12-13_235204_...`) instead of the actual `2026-12-14_*` directories in `journal/`.

4. **Gibbs overshoot numbers contradict each other within `README.md` and `temporal.jl`**
   - [README.md](README.md#L205-L207) gives single-atom `P_max = 1.138` at `f_max = 400`, then [L218-L222](README.md#L218-L222) says "Same run, same grid, single atom" and lists `:none` as `P_max = 1.178`. Meanwhile [src/temporal.jl](src/temporal.jl#L16-L17) says `13%` at `t ≈ 0.01` for a 100-atom chain vs. [README.md](README.md#L200) saying `P ≈ 1.18` at `t ≈ 0.002`.

5. **Inaccurate claims in `README.md` about the 2020 Python code (`master2`)**
   - [README.md](README.md#L188-L190) says the 2020 code "always built the `n + 2n(n-1)` matrix". In `master2`, `main.py` and `temporal_conversion.py` defaulted to `solver='3'`, which called `super_matrix_small` (`n × n`), while `solver='4'` called `super_matrix_ext` (`n + 2n(n-1)`).
   - [README.md](README.md#L176-L177) says the Python time transform lacked `dω`, causing scaling with `nof`. In `master2:novelnnf/wave_pack.py`, `convolution2` used `np.trapz(..., freq_c, domega)` (which already included `dω`) and was only missing the constant `1/(2π)` factor.

---

## 4. What Remains Unclear / Open Questions

1. **Authoritative transport channel (`σ⁺σ⁺` vs. `σ→π`)**: [README.md](README.md#L64-L69) and [src/green.jl](src/green.jl#L148-L153) explicitly leave open whether the elastic coupling should be `σ⁺σ⁺` (as coded) or `σ→π` (per the author's reading of PRA 103, 043716), and what the exact ground/excited state ordering (`[σ⁻, π, σ⁺]` vs. Python's `e+ e0 e-` comment) is supposed to be against the paper.
2. **Whether the Raman matrix should stay pinned to the 2020 output or be fixed**: Fixing the `gk` (`m = 0` vs. `m = -1`) index swap in `_raman_matrix` would break the entry-by-entry test against [test/reference/raman_supermatrix_n3.txt](test/reference/raman_supermatrix_n3.txt). It is unclear whether the goal is fidelity to the 2020 code or physical correctness against the paper.
3. **Comparison against the paper's figures & `master2:data/29.05.20/figures.csv`**: No tests or scripts compare the restored Julia traces against the published PRA 2021 figures or the CSV archived on `master2`, so it is unclear whether the current outputs actually reproduce the paper.
4. **Factor of `2π` in `EPS_RATIO`**: [src/green.jl](src/green.jl#L43) sets `EPS_RATIO = 2π * 6.065 / (384 * 1e6)` (for Rb-87 D2, `Γ/2π = 6.065 MHz` and `ν₀ = 384 THz`, so `2π` would normally cancel). It is unclear whether the extra `2π` is intentional or an inherited bug.
5. **Intended definition of `inplace`**: Should `inplace` be the total population remaining in the initially excited segment (`∑_{i ∈ excited} |ψ_i(t)|²`, starting at `1`), or literally `∑ |c_i|² |ψ_i(t)|²` (starting at `1/n`)?
6. **Duplicated disorder and random chain geometry in `scenarios()`**: [src/scenarios.jl](src/scenarios.jl#L30) builds one random `absorber` and reuses the exact same positions twice in `absorb_one_side` and `absorb_env` (instead of two independent realizations). Also, random chains span `[0, n*d]` without starting at `0` (altering the effective `gap`) and have no minimum inter-atomic separation (which would diverge if `radiation = true`). Unclear whether this is meant to stay identical to `master2:main.py` or be cleaned up.
7. **Scope of `radiation = true` and `propagator_trace`**: Is the radiation-mode model supposed to be fixed and validated, or deprecated? And for `propagator_trace` ([src/temporal.jl](src/temporal.jl#L124-L140)), should `V` be evaluated at detuning `0` instead of `ω0 = 1.0`, and how should non-Markovian / retardation regimes (or near-defective non-Hermitian `H`) be handled?
8. **Role of `left_pulse` / `right_pulse` in the `:raman` basis**: [src/temporal.jl](src/temporal.jl#L81-L82) zero-pads the plane-wave overlaps over the Raman subspace, so Raman populations do not contribute to `left`/`right`; it is unclear whether that is physically intended.
