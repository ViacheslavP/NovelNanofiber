# Journal

Every calculation lives here: one directory per run, named by the UTC timestamp
and the block size.

```
<julia> --project=. scripts/run_journal.jl
```

produces

```
journal/2026-12-13_225558_n100/
    meta.toml          what produced the run: date, Julia version, seed, grids,
                       mode constants, γ_wg
    <scenario>.csv     one file per configuration
```

## Columns

| column            | meaning                                                       |
|-------------------|---------------------------------------------------------------|
| `t`               | time, in `1/ω₀`                                               |
| `population`      | `Σ_i |ψ_i(t)|²` — excitation left in the chain                 |
| `initial_overlap` | `|⟨ψ₀|ψ(t)⟩|²` — overlap with the state that was prepared      |
| `inplace`         | `Σ_i |c_i|² |ψ_i(t)|²` — part that never left its own atom     |
| `left_pulse`      | `|⟨L|ψ(t)⟩|²`, `L = exp(-2πi z)` — backward-propagating pulse  |
| `right_pulse`     | `|⟨R|ψ(t)⟩|²`, `R = exp(2πi z)` — forward-propagating pulse    |

## Scenarios

`dicke`, `collective` (mirror | excited | mirror), `single_defect`,
`two_defects`, `absorb_one_side`, `absorb_env` — the six configurations of the
2020 run, with 100-atom blocks and half- or quarter-wavelength gaps.

## Reading the traces

Populations for `t ≲ 0.05` are an artefact of the finite frequency window: the
step at `t = 0` is only half captured and rings. Everything after `t = 0.1` is
physical. The excitation is absent for `t < 0` (values around `1e-7` are the
window tail, not signal).

Old runs are kept as they are. A rerun with a different parameter set gets a new
directory; `meta.toml` says which is which, so nothing here has to be
overwritten.
