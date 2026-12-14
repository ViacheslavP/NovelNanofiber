# Project Review: Status & Remaining Open Questions

This review tracks the contradictions and open questions found across the Julia
rewrite (`src/`, `test/`, `scripts/`, `journal/`, `.github/`, `README.md`) when
cross-checked against the 2020 Python sources on branch `master2`.

---

## Resolved

### Resolved in `967cf45`
- **Detuning axis**: resonance is at `ω = 0`; removed the spurious `ω₀ = 1.0` pole shift from `resolvent`, `spectrum`, and `propagator_trace`.
- **Length & guided-phase units**: positions, spacings, and gaps are in `λ̄`; Bragg spacing is `guided_half_wavelength(mode) = π/k`; `Chain` carries `k` and `kernel` rejects mismatched `k`.
- **`gamma_wg` scaling**: scales with `γ` and `λ³` consistently with `dipole(p)`.
- **`full_mode` flag**: renamed inverted `paraxial` keyword to `full_mode`.
- **`inplace` definition**: changed from `Σ |c_i|² |ψ_i(t)|²` (starting at `1/n`) to excited-segment population (starting at `1`).
- **API, CI, and docs**: removed undefined `pulses` export; aligned `Project.toml` (`julia = "1.10"`) with CI; fixed stale Gibbs numbers, `journal/README.md` pulse normalization, `test_green.jl` comment, and inaccurate claims about the 2020 Python code.

### Resolved in the follow-up fix pass
- **Radiation-mode `rposf` phase**: fixed `exp.(2π * im .* rposf)` → `exp.(im .* rposf)` in `D1`, `D2`, and `_sub_propagator` ([src/green.jl](src/green.jl#L74-L103)) so the free-space exponent matches `rposf` in `λ̄` (`k₀ Δz`).
- **Stale docstrings in `src/`**: updated [src/NovelNanofiber.jl](src/NovelNanofiber.jl#L5-L17), [src/green.jl](src/green.jl#L10-L15), [src/solvers.jl](src/solvers.jl#L4-L11), [src/temporal.jl](src/temporal.jl#L8,L95-L120), and [src/mode.jl](src/mode.jl#L101,L126-L130) (removing leftover `ω₀`, `- Σ`, `1/ω₀`, unnormalized `L`/`R`, and fixing the `:E` / `:Ez` / `:dE` azimuthal dependence).
- **`inplace` in `:raman`**: `_excited_segment_states` ([src/temporal.jl](src/temporal.jl#L65-L84)) now includes Raman basis states whose excited atom sits in the excited segment.
- **Geometry validation & `Chain` default `k`**: `kernel` ([src/green.jl](src/green.jl#L69-L72)) now validates `ch.k ≈ m.k`, `p.n0 ≈ m.n`, and `p.ar ≈ m.ar`; `Chain`/`chain` default `k` changed from `2π` to `1.0` (free-space `k₀ = 1/λ̄`).
- **Journal script, git commit provenance, and workflow**: `_git_commit()` ([src/journal.jl](src/journal.jl#L57-L65)) runs relative to the repo root and appends `-dirty` on uncommitted changes; `argval` ([scripts/run_journal.jl](scripts/run_journal.jl#L15-L34)) handles `--key value` and `--key=value` consistently (last wins, preserves `=`, errors on missing value); `scripts/run_journal.jl` forwards `γ, λ, full_mode` to `gamma_wg` and logs `mode.ar`/`mode.n`; `.github/workflows/journal.yml` only passes `--nof`/`--fmax` when `method == "spectrum"`.
- **Terminology & unit distinctions**: [README.md](README.md) now distinguishes optical carrier `ω` in `guided_mode` from detuning `ω` in `resolvent`/`spectrum`, and calls `n + 2n(n-1)` the single-Raman subspace rather than "all Raman states".

---

## Remaining Open Questions (Need Paper / Reference Decisions)

1. **Raman in/out sublevel swap**: `_raman_matrix` ([src/green.jl](src/green.jl#L193-L214)) maps incoming Raman states (`sr`/`sr+1`) from `[π, σ⁻]` but outgoing transitions (`gk = 0, 1`) from `[σ⁻, π]`. Inherited from 2020 and pinned by [test/reference/raman_supermatrix_n3.txt](test/reference/raman_supermatrix_n3.txt); needs verification against PRA 103, 043716 before altering the reference.
2. **Phase sign in `join_chains`**: `excited_chain` uses `exp(-ikz)` while `join_chains` applies `exp(+ik·offset)` ([src/chains.jl](src/chains.jl#L56,L87)). Inherited from 2020 and pinned by [test/test_chains.jl](test/test_chains.jl#L31-L33).
3. **`radiation = true` model**: `D1` and `D2` still carry opposite-sign exponentials (`exp(+i rposf)` vs `exp(-i rposf)`), and `p.ddi` scales all three terms where 2020 Python gated only the near-field `1/r³` term ([src/green.jl](src/green.jl#L77-L79)). Unvalidated and off by default.
4. **Factor of `2π` in `EPS_RATIO`**: [src/green.jl](src/green.jl#L43) sets `EPS_RATIO = 2π * 6.065 / (384 * 1e6)` (for Rb-87 D2, `Γ/2π = 6.065 MHz`, `ν₀ = 384 THz`, so `2π` would normally cancel).
5. **Duplicated random absorber & random chain geometry**: [src/scenarios.jl](src/scenarios.jl#L33,L43,L45) reuses a single random `absorber` twice in `absorb_one_side` and `absorb_env`, and random chains start at random `z[1] > 0` with no minimum inter-atomic separation.
6. **Validation against PRA 103, 043716 figures**: no automated comparison yet against the published figures or `master2:data/29.05.20/figures.csv`.
7. **Polarisation label (`σ⁺` vs `σ⁻`)**: for `F_g = 1, m = +1 → F_e = 0, m_e = 0`, the elastic transition is `Δm = -1` (`σ⁻`), whereas `[3,3]` is labelled `σ⁺σ⁺` (numerically identical to `[1,1]` in `:elastic`, potentially relevant to helicity signs in `:raman`).
