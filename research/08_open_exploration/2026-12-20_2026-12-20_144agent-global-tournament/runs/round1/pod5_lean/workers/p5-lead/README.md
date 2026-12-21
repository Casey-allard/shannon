# p5-lead — Pod 5 staging build and aggregate

## What is proved in Lean

`LeadAggregate.lean` imports the staged read-only `ShannonC7.CycleC7` (which imports
`ShannonC7.Defs`) and proves, with only the allowed kernel axioms:

- `Pod5Lead.lead_c7_indepSet`: the explicit set `{0, 2, 4} : Finset (ZMod 7)` is an
  independent set of the kernel-computable 7-cycle `ShannonC7.C7`.
- `Pod5Lead.lead_c7_indepNum_ge_three`: `3 ≤ C7.indepNum`.
- `Pod5Lead.lead_c7_indepNum_eq_cycleGraph_indepNum`: `C7.indepNum` equals
  `(SimpleGraph.cycleGraph 7).indepNum` (transport via `c7IsoCycleGraph`).

Compile log: `LeadAggregate.lean.compile.log` (`exit_code=0`, axiom lines:
`[propext, Quot.sound]`, `[propext, Classical.choice, Quot.sound]`,
`[propext, Classical.choice, Quot.sound]`).

`LeadRepoAxiomAudit.lean` imports the 9 lead-built staged read-only modules
(`Fekete`, `Lovasz`, `LovaszC7`, `CubicBounds`, `Haemers`, `NonPerronBarrier`,
`SmallPowers`, `StructuralBounds`, `ComplementDuality`), `#check`s 17 public
theorems/defs, and `#print axioms`-audits 16 representative repository theorems.
Compile log `LeadRepoAxiomAudit.lean.compile.log`: `exit_code=0`, all 16 axiom
lines are `[propext, Classical.choice, Quot.sound]` (zero `sorryAx`).
Full parsed evidence is in `../LEAN_INVENTORY.json` (`compiled_files` and
`axiom_checks`). Note: `p5-w21` prints `choice` because its file has
`open Classical`; that is the pretty-printer abbreviation of `Classical.choice`.

The naive upper bound `α(C7) ≤ 3` (and hence exact `α(C7)=3`) is the separate
assignment of `p5-w22`; the value is already certified in `ShannonC7/SmallPowers.lean`
and `ShannonC7/AlphaC7Cube.lean`. This module is only a staging/aggregation smoke check,
not a new Θ(C7) theorem.

## Staging build (not a claim about Θ(C7))

- `staging/` is a scratch copy under the pod directory of `lakefile.toml`,
  `lake-manifest.json`, `lean-toolchain` and the read-only `ShannonC7/*.lean`
  sources (repository `ShannonC7/`, `lakefile.toml`, `lake-manifest.json` untouched).
- `lake exe cache get` fetched the Mathlib v4.32.2 olean cache
  (`logs/mathlib_cache_get.log`, 8639 files, `cache_exit=0`).
- `lake build ShannonC7.Defs ShannonC7.CycleC7` built both staged modules in
  staging (`logs/staging_build_defs_cycle.log`, `build_exit=0`, 2046 jobs).
- Further lead builds compiled 13 staged read-only repository modules in total:
  `Defs`, `CycleC7`, `Decimal`, `TrieVerifier`, `Fekete`, `Lovasz`, `LovaszC7`,
  `CubicBounds`, `Haemers`, `NonPerronBarrier`, `SmallPowers`, `StructuralBounds`,
  `ComplementDuality` (`logs/staging_build_upper_fekete.log`,
  `logs/staging_build_structural_complement.log`, both `build_exit=0`).
- `staging/.gitignore` excludes the generated `.lake/` cache (~7.5 GB) and `.tmp/`
  from version control; repository `scratch/` remains `.gitkeep` only.
- The 23 workers each compile their own scratch `.lean` module with
  `lake env lean` from the staging tree (no `lake build` by workers).

## What is only inventory / orchestration

- `../LEAN_INVENTORY.json` / `../LEAN_INVENTORY.md`: aggregate inventory of compiled
  worker modules and reusable repository definitions (assembled after worker completion).
- `../ROSTER.json`, `../ROSTER.md`, `../ORCHESTRATION.md`: roster and protocol.
- `scripts/archive_search.py` failed in this macOS workspace because it hard-codes
  `/home/callard/shannon` paths; prior-art checks used the grep tool over `ShannonC7/`.

## Falsifier

Re-run the compile command recorded in `LeadAggregate.lean.compile.log`; a nonzero exit
or an axiom outside `{propext, Classical.choice, Quot.sound}` refutes the claim.
