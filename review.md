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

### Resolved in `9ddb5b3`–`f58c912`
- **Phase sign in `join_chains`**: fixed to `exp(-ik·offset)` (`9ddb5b3`), matching `excited_chain`'s `exp(-ikz)` ramp.
- **Retarded free-space `D1`/`D2` kernel**: moved `exp.(im .* rposf)` to the numerator of `D2`, zeroed the diagonal of `D2`, and gated only the near-field `1/r³` term with `p.ddi` ([src/green.jl](src/green.jl#L95-L105)). Both `D1` and `D1 + D2` now satisfy the exact isotropic retarded Dicke limit `Im → -2/3` (`d₀² Im → -(γ/3)/2` per tripod channel).
- **Tripod Clebsch–Gordan units & Raman in/out sublevel swap**: verified from first principles (`F_g = 1 → F_e = 0` has equal `1/3` weight on all three ground sublevels, giving `|d₀|² = γλ̄³/4`) and fixed the swapped `(sr, sr+1)` incoming Raman transitions in [src/bases.jl](src/bases.jl#L101-L108), restoring exact reciprocity `|V| = |Vᵀ|` while still testing against the untouched 2020 reference [test/reference/raman_supermatrix_n3.txt](test/reference/raman_supermatrix_n3.txt).
- **Factor of `2π` in `EPS_RATIO`**: fixed to `6.065 / (384 * 1e6)` ([src/green.jl](src/green.jl#L67)) since `2π` cancels between `Γ/2π` and `ω₀/2π`.
- **Elastic projection of `left_pulse`/`right_pulse`**: confirmed intentional by the author (Raman signal was negligible and omitted from pulse plots).
- **SOLID architecture & pure-Julia CUDA extension**: extracted [src/bases.jl](src/bases.jl) (`AbstractBasis`), [src/backends.jl](src/backends.jl) (`AbstractBackend`, `CPUBackend`, `GPUBackend`), and [ext/NovelNanofiberCUDAExt.jl](ext/NovelNanofiberCUDAExt.jl) (replacing the original `.cu` kernels with pure-Julia `@cuda` + batched cuBLAS/cuSOLVER, verified on RTX 4080 to `≤ 10⁻¹⁵`).

---

## Remaining Open Questions

1. **Phenomenological radiation-mode subtraction**: `_sub_propagator` (`k·Δz < L = 2π`) in [src/green.jl](src/green.jl#L139-L140) remains unvalidated and off by default (`radiation = false`).
2. **Duplicated random absorber & random chain geometry**: [src/scenarios.jl](src/scenarios.jl#L33,L43,L45) reuses a single random `absorber` twice in `absorb_one_side` and `absorb_env`, and random chains start at random `z[1] > 0` with no minimum inter-atomic separation.
3. **Comparison against PRA 103, 043716 figures**: original numerical data are no longer available, so direct comparison against the published figures remains open.
4. **Polarisation label (`σ⁺` vs `σ⁻`)**: for `F_g = 1, m = +1 → F_e = 0, m_e = 0`, the elastic transition is `Δm = -1` (`σ⁻`), whereas `[3,3]` is labelled `σ⁺σ⁺` (numerically identical to `[1,1]` in `:elastic`).
