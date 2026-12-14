# Journal

Every calculation lives here: one directory per run, named by the UTC timestamp
and the block size.

```
journal/<timestamp>_n<block>_<basis>_<method>/
    meta.toml          what produced the run: date, Julia version, seed, basis,
                       method, grids, mode constants, γ_wg
    <scenario>.csv     one file per configuration, not committed (200 KB each,
                       rebuilt in seconds from meta.toml)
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

`L` and `R` are not unit vectors (`|L| = √n`), so the two pulse columns scale
with the chain length: compare them between runs of the same size, not with 1.

## Scenarios

`dicke`, `collective` (mirror | excited | mirror), `single_defect`,
`two_defects`, `absorb_one_side`, `absorb_env` — the six configurations of the
2020 run, with 100-atom blocks and half- or quarter-wavelength gaps.

Runs are named `<timestamp>_n<block>_<basis>_<method>`. `…_elastic_propagator` is
the Rayleigh channel only (`dim = n`) with the residue transform; `…_raman_propagator`
includes the two Raman states per atom pair (`dim = n + 2n(n-1)`), which is why
its blocks are small — at `n = 100` that matrix is 19900×19900.

## Reading the traces

With `--method propagator` (the default) `population` starts at 1 and decays: the
transform is done by residues, so there is no artefact at `t = 0`. With
`--method spectrum` the frequency grid is swept instead and the spectrum is
smoothed with `--window hann` (default) before the transform; that removes the
Gibbs spike, but `P(0) = 0.25` stays — see the top-level README. The excitation
is absent for `t < 0` in both.

Old runs are kept as they are. A rerun with a different parameter set gets a new
directory; `meta.toml` says which is which, so nothing here has to be
overwritten.
