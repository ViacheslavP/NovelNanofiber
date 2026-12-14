# Journal

Every calculation lives here: one directory per run, named by the UTC timestamp,
the block size, the basis and the method.

```
journal/<timestamp>_n<block>_<basis>_<method>/
    meta.toml          the inputs of the run: date, commit, package and Julia
                       versions, seed, block size, spacing, basis, method,
                       window, geometry (fiber radius, index, chain radius),
                       γ, λ, full_mode, radiation, ddi, mode cutoff
    <scenario>.csv     one file per configuration, not committed (200 KB each,
                       rebuilt in seconds from meta.toml)
```

Derived numbers are not in `meta.toml` on purpose: `k`, `v_g` and `γ_wg` are
outputs of the geometry recorded there, and a reader cannot tell an output from
a parameter once both sit in the same file (`spacing` records the lattice input
`d` passed to `scenarios`, which defaults to `π/k`). `commit` appends `-dirty`
when the repository has uncommitted changes.

## Units

Time is in `1/γ`; lengths are in the free-space reduced wavelength `λ̄`; the atoms
are half a guided wavelength apart, `d = π/k`. Frequencies are detunings — zero is
the atomic resonance.

## Columns

| column            | meaning                                                          |
|-------------------|------------------------------------------------------------------|
| `t`               | time, in `1/γ`                                                   |
| `population`      | `Σ_i |ψ_i(t)|²` — excitation left in the whole chain               |
| `initial_overlap` | `|⟨ψ₀|ψ(t)⟩|²` — overlap with the state that was prepared          |
| `inplace`         | `Σ_{excited∈segment} |ψ(t)|²` — population left in the excited segment (including Raman states excited there) |
| `left_pulse`      | `|⟨L|ψ(t)⟩|²`, `L = exp(-ikz)/√n` — backward-propagating pulse     |
| `right_pulse`     | `|⟨R|ψ(t)⟩|²`, `R = exp(ikz)/√n` — forward-propagating pulse       |

`inplace` starts at 1: it is the paper's "central segment" probability, not the
per-atom overlap `Σ|c_i|²|ψ_i|²` of the 2020 code, which starts at `1/n`.

`L` and `R` are unit vectors, so the two pulse columns are bounded by 1, but at
half a guided wavelength `L = ±R` — they are not orthogonal, and their sum is not
a probability.

## Scenarios

`dicke`, `collective` (mirror | excited | mirror), `single_defect`,
`two_defects`, `absorb_one_side`, `absorb_env` — the six configurations of the
2020 run, with 100-atom blocks and half- or quarter-guided-wavelength gaps.

Runs are named `<timestamp>_n<block>_<basis>_<method>`. `…_elastic_propagator` is
the σ→σ channel only (`dim = n`) with the residue transform; `…_raman_propagator`
includes the two Raman states per atom pair (`dim = n + 2n(n-1)`), which is why
its blocks are small — at `n = 100` that matrix is 19900×19900.

## Reading the traces

With `--method propagator` (the default) `population` starts at 1 and decays: the
transform is done by residues, so there is no artefact at `t = 0`. With
`--method spectrum` the frequency grid is swept instead and the spectrum is
smoothed with `--window hann` before the transform; that removes the Gibbs
spike, but `P(0) = 0.25` stays — see the top-level README. The excitation is
absent for `t < 0` in both.

Old runs are kept as they are. A rerun with a different parameter set gets a new
directory; `meta.toml` says which is which, so nothing here has to be
overwritten.
