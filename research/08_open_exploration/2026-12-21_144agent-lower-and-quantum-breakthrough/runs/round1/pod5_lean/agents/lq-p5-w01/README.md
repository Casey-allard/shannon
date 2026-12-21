# lq-p5-w01 — cyclic distance on `Fin n` (pure Lean 4.32.2 `Init`)

**Agent:** `lq-p5-w01` (Pod 5, `pod5_lean`)
**Task:** `cycdist`
**Status:** all required targets proved (Lean); compile exit code **0**.

## Files

| file | content |
|---|---|
| `lq-p5-w01.lean` | self-contained Lean 4.32.2 file (`import Init`, `import Init.Omega` only) |
| `compile.log` | exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w01.lean` |
| `axioms.log` | exact `#print axioms` lines extracted from `compile.log` |
| `compile.exit` | shell exit code (`exit_code=0`) |
| `README.md` | this file |
| `submission.json` | machine-readable submission |

No Mathlib / Std / Lake / packages. No `sorry`, `admit`, `axiom`,
`native_decide`, `unsafe`, `partial`, or `#eval` in the proof file.

## Canonical definition

```lean
namespace Pod5

def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)
```

## Exact compiled theorem statements

All names are in namespace `Pod5`.

1. `Pod5.p5Cyc_eq_of_le` (helper, `b ≤ a < n`, `0 < n`):
   `p5Cyc n a b = min (a - b) (n - (a - b))`.
2. `Pod5.p5Cyc_eq_of_ge` (helper, `a ≤ b < n`, `0 < n`):
   `p5Cyc n a b = min (b - a) (n - (b - a))`.
3. `Pod5.p5Cyc_symm {n : Nat} (a b : Fin n) :`
   `p5Cyc n a.val b.val = p5Cyc n b.val a.val`.
4. `Pod5.p5Cyc_lt {n : Nat} (hn : 0 < n) (a b : Fin n) :`
   `p5Cyc n a.val b.val < n`.
5. `Pod5.p5Cyc_le_half {n : Nat} (hn : 0 < n) (a b : Fin n) :`
   `2 * p5Cyc n a.val b.val ≤ n`.
6. `Pod5.p5Cyc_zero_iff {n : Nat} (hn : 0 < n) (a b : Fin n) :`
   `p5Cyc n a.val b.val = 0 ↔ a = b`.
7. `Pod5.p5Cyc7_lt_two_iff (a b : Fin 7) :`
   `p5Cyc 7 a.val b.val < 2 ↔ a = b ∨ p5Cyc 7 a.val b.val = 1`.
8. `Pod5.p5Cyc7_eq_one_iff_adj (a b : Fin 7) :`
   `p5Cyc 7 a.val b.val = 1 ↔ (a.val + 1) % 7 = b.val ∨ (b.val + 1) % 7 = a.val`.
9. `Pod5.p5Cyc_eq_one_iff_adj_of_le {n : Nat} (hn : 1 < n) (a b : Fin n) (hba : b.val ≤ a.val) :`
   `p5Cyc n a.val b.val = 1 ↔ (a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val`
   (extra general-`n` lemma).
10. `Pod5.p5Cyc_eq_one_iff_adj {n : Nat} (hn : 1 < n) (a b : Fin n) :`
    `p5Cyc n a.val b.val = 1 ↔ (a.val + 1) % n = b.val ∨ (b.val + 1) % n = a.val`
    (extra general-`n` lemma for `n ≥ 2`).

## Axioms (`#print axioms`)

| theorem | axioms |
|---|---|
| `Pod5.p5Cyc_eq_of_le` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc_eq_of_ge` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc_symm` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc_lt` | `propext` |
| `Pod5.p5Cyc_le_half` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc_zero_iff` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc7_lt_two_iff` | `propext`, `Quot.sound` |
| `Pod5.p5Cyc7_eq_one_iff_adj` | none |
| `Pod5.p5Cyc_eq_one_iff_adj_of_le` | `propext`, `Classical.choice`, `Quot.sound` |
| `Pod5.p5Cyc_eq_one_iff_adj` | `propext`, `Classical.choice`, `Quot.sound` |

Every axiom set is contained in `{propext, Classical.choice, Quot.sound}`.
The `Fin 7` adjacency equivalence is closed by kernel `decide` over the 49 pairs
(`of_decide_eq_true rfl`, not `native_decide`), hence depends on no axioms.

## Proof ideas

- **Case formulas.** For `b ≤ a < n`, `a + n - b = n + (a - b)`; reducing mod `n`
  and using `a - b < n` gives `d = a - b`. For `a ≤ b < n`, either `a = b`
  (then the distance is `0`) or `a + n - b = n - (b - a) ∈ (0, n)`, giving
  `d = n - (b - a)` and, after `Nat.min_comm`, `min (b-a) (n-(b-a))`.
- **Symmetry / zero / bounds.** All follow from the two case formulas and
  arithmetic (`omega`) on `a.val, b.val < n`: e.g. `min m (n-m) = 0` with
  `m < n` forces `m = 0`, and `p5Cyc ≤ d` plus `p5Cyc ≤ n-d` gives
  `2 * p5Cyc ≤ n`.
- **`p5Cyc7_lt_two_iff`.** A Nat strictly below `2` is `0` or `1`; the `0`
  branch is exactly `p5Cyc_zero_iff`.
- **`p5Cyc7_eq_one_iff_adj`.** Kernel evaluation of the decidable statement on
  `Fin 7 × Fin 7` (49 cases).
- **General-`n` adjacency (extra).** For `b ≤ a`, `min (a-b) (n-(a-b)) = 1`
  iff `a-b = 1` or `a-b = n-1`; modulo `n`, `(b+1)%n = a` is equivalent to
  `a = b+1` and `(a+1)%n = b` is equivalent to `a = n-1 ∧ b = 0`. The case
  `a ≤ b` follows by symmetry. Requires `1 < n` (at `n = 1`, `Fin 1` has no
  nontrivial adjacency but `(0+1)%1 = 0`).

## Compile command and result

```
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w01
/opt/homebrew/bin/lean lq-p5-w01.lean > compile.log 2>&1; echo $?
# -> 0
```

Lean version: `Lean (version 4.32.2, arm64-apple-darwin24.6.0, commit f3b06c705e6c85f5314019d5d3baab0fec5b580c, Release)`.
Wall time of the final compile: about 3 s.

## What compiled / what did not

- Compiled: all 10 theorems above, exit code 0, zero `sorry`/`admit`/
  `axiom`/`native_decide`.
- Not attempted by design (outside this `cycdist` task): the torus floor-map
  lemma, Cartesian-product packing engine, and `ThetaGe` lower-bound results
  (assigned to other workers / this pod's formalization tasks).
- Blockers: none.
