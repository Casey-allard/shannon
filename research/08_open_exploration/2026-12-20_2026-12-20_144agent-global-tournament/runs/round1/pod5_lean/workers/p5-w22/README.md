# p5-w22 — Odd-cycle independence (`α(C7) = 3`)

**Status:** `proved (Lean)` (fresh compilation in `pod5_lean/staging`, `exit_code=0`).

## What is proved

`OddCycleIndependence.lean` proves the following theorems in namespace
`OddCycleIndependence` (all kernel-checked, no `sorry`, `admit`, custom `axiom`,
`native_decide`, `partial`, or `unsafe`):

| Theorem | Statement |
|---|---|
| `c7_disjoint_translate` | For an independent `s : Finset (ZMod 7)`, `s` is disjoint from `s.image (fun x => x + 1)`. |
| `c7_indepSet_card_le_three` | Every independent `s : Finset (ZMod 7)` has `s.card ≤ 3`. |
| `c7_witness_isIndepSet` | The explicit set `{0, 2, 4} : Finset (ZMod 7)` is independent in `ShannonC7.C7`. |
| `c7_witness_card` | `({0, 2, 4} : Finset (ZMod 7)).card = 3`. |
| `c7_indepNum_ge_three` | `3 ≤ ShannonC7.C7.indepNum`. |
| `c7_indepNum_le_three` | `ShannonC7.C7.indepNum ≤ 3`. |
| `c7_indepNum_eq_three` | **`ShannonC7.C7.indepNum = 3`.** |
| `cycleGraph7_indepNum_eq_three` | `(SimpleGraph.cycleGraph 7).indepNum = 3` (bridge via `ShannonC7.c7IsoCycleGraph`). |

### Proof idea

* **Upper bound:** an independent set `S ⊆ ZMod 7` cannot contain two consecutive
  vertices, so `S` and `S + 1` are disjoint. Therefore
  `2 * |S| = |S ∪ (S + 1)| ≤ |ZMod 7| = 7`, giving `|S| ≤ 3`.
* **Lower bound:** `{0, 2, 4}` has cardinality 3, and its pairwise differences are
  never `±1` in `ZMod 7`, so it is independent. `c7_witness_isIndepSet` discharges
  the finite checks with the kernel `decide` tactic (no `native_decide`).

## Compilation evidence

* Command (run from `pod5_lean/staging`, lead-prepared Mathlib v4.32.2 cache and
  lead-built `ShannonC7.Defs` / `ShannonC7.CycleC7` oleans):
  ```
  lake env lean .../workers/p5-w22/OddCycleIndependence.lean
  ```
* Captured output: `OddCycleIndependence.lean.compile.log`; `exit_code=0`.
* `#print axioms` (in the log):
  * `c7_witness_isIndepSet`, `c7_witness_card`: `[propext, Quot.sound]`.
  * All other listed theorems: `[propext, Classical.choice, Quot.sound]`.
  * No `sorryAx`, no custom axioms.

## Prior art / novelty

This is a **standalone lightweight reproof**, not a new mathematical result. The
repository already contains:

* `ShannonC7.alpha_c7_pow1 : (strongPowPi (SimpleGraph.cycleGraph 7) 1).indepNum = 3`
  in `ShannonC7/SmallPowers.lean` (uses `c7_sliceDoubleCount` + 3-word witness);
* `ShannonC7.cycleGraph7_indepNum_eq_three : (SimpleGraph.cycleGraph 7).indepNum = 3`
  in `ShannonC7/SlicePotentialBarrier.lean` (bridged from `alpha_c7_pow1`);
* `private lemma alpha_c7_le_three` in `ShannonC7/AlphaC7Cube.lean` (the same
  translate double-counting argument on `ZMod 7`, used privately in the `d = 3` upper bound);
* `ShannonC7.c7_sliceDoubleCount` in `ShannonC7/CycleC7.lean`.

The only purpose of this file is a self-contained, easy-to-reuse kernel proof of
`α(C7) = 3` in the staging tree. It does not change the certified corridor for
`Θ(C7)` and makes no asymptotic claim.

## Search / tooling note

`scripts/archive_search.py --lean` is broken in this macOS workspace (it hardcodes
`/home/callard/...` paths and the venv is absent). Prior-art lookup was therefore
done with the `grep` tool over `ShannonC7/` for `indepNum`, `C7`, `alpha_c7`,
`sliceDoubleCount`; the matching declarations are listed above.

## Falsifier

Any independent `Finset (ZMod 7)` of cardinality ≥ 4 (a counterexample to
`c7_indepSet_card_le_three`), or any Lean error / non-allowed axiom in the compile
log.
