# lq-p5-w18 — Pod 5 seed_d5 kernel formalization (d=5, M=367 seed)

## Task

Formalize the read-only seed `seeds/d5_M367.txt` (367 points in `Z_7^5`,
sha256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`)
in pure Lean 4.32.2 (`Init` only, no Mathlib/Std/Lake, no `native_decide`,
zero `sorry`/`admit`/`axiom`/`unsafe`/`partial`), with:

- the canonical Pod 5 definitions from `WORKER_BRIEF.md` §3;
- a computable Bool checker with a kernel-checked soundness theorem;
- an attempt at full 367-point kernel verification (`67,161` pairs);
- an honest fallback if the full kernel check is too slow: exact `#eval`
  receipt on all 367 points, a kernel-certified smaller subset, and a precise
  blocker note.

## Deliverable file

Primary compiled file: `lq-p5-w18.lean` (imports only `Init`, `Init.Omega`).
Compiled from this directory with `/opt/homebrew/bin/lean lq-p5-w18.lean`,
exit code `0`, log in `compile.log`.

Timing (`/usr/bin/time -p`, shared machine under heavy concurrent load,
load average ~91–145):

```
real 102.94
user 8.84
sys 1.11
```

`#eval` receipts in `compile.log` (compiled, exact full 367-point data):

```
true
367
true
```

- `#eval p5CheckList p5SeedD5Full` → `true` (all 367 points, 67,161 pairs,
  executable check only — **not** a kernel proof);
- `#eval p5SeedD5Full.length` → `367`;
- `#eval p5CheckList p5SeedD5Sub` → `true` (first 100 points).

An isolated `eval_full.lean` (same definitions and full data, no kernel subset
claim) also returns `true`/`367`; timing `real 7.34` s (`user 1.01`,
`sys 0.56`) is recorded in `eval_receipt.txt`.

## Exact theorem statements (in `lq-p5-w18.lean`, namespace `Pod5`)

Definitions copied from `WORKER_BRIEF.md` §3: `p5Cyc`, `TorusPoint`,
`p5TorusConflict`, `p5TorusPacking`, `Z7Point`, `p5Z7Conflict`,
`p5Z7Packing`, `ThetaGe`, `ThetaGeRat`.

Checker and soundness:

```lean
def p5ConfNat (a b : Nat) : Bool :=
  let raw := if a ≥ b then a - b else b - a
  decide (raw ≤ 1) || decide (raw = 6)

def p5Z7ConflictB (x y : Z7Point 5) : Bool :=
  p5Idx5.all (fun i => p5ConfNat (x i).val (y i).val)

def p5OkWith (x : Z7Point 5) (ys : List (Z7Point 5)) : Bool :=
  ys.all (fun y => ! p5Z7ConflictB x y)

def p5CheckList : List (Z7Point 5) → Bool
  | [] => true
  | x :: xs => p5OkWith x xs && p5CheckList xs

theorem p5CheckList_sound : ∀ S : List (Z7Point 5),
    p5CheckList S = true → p5Z7Packing 5 S
```

Auxiliary kernel-checked lemmas (all in `Pod5`):

```lean
theorem p5Cyc7_symm (a b : Fin 7) :
    p5Cyc 7 a.val b.val = p5Cyc 7 b.val a.val
theorem p5Cyc7_self (a : Fin 7) : p5Cyc 7 a.val a.val < 2
theorem p5ConfNat_iff_fin (a b : Fin 7) :
    p5ConfNat a.val b.val = true ↔ p5Cyc 7 a.val b.val < 2
theorem p5Idx5_eq_finRange : p5Idx5 = List.finRange 5
theorem p5MemIdx5 (i : Fin 5) : i ∈ p5Idx5
theorem p5Z7ConflictB_iff (x y : Z7Point 5) :
    p5Z7ConflictB x y = true ↔ p5Z7Conflict 5 x y
theorem p5Z7Conflict_symm (x y : Z7Point 5) :
    p5Z7Conflict 5 x y ↔ p5Z7Conflict 5 y x
theorem p5Z7ConflictB_self (x : Z7Point 5) : p5Z7ConflictB x x = true
theorem p5And_left {a b : Bool} (h : (a && b) = true) : a = true
theorem p5And_right {a b : Bool} (h : (a && b) = true) : b = true
theorem p5Not_true {b : Bool} (h : (!b) = true) : b = false
theorem p5OkWith_spec {x y : Z7Point 5} {ys : List (Z7Point 5)} :
    p5OkWith x ys = true → y ∈ ys → p5Z7ConflictB x y = false
```

Kernel-certified subset (first 100 seed rows, `4,950` pairs):

```lean
theorem p5SeedD5Sub_check : p5CheckList p5SeedD5Sub = true := by decide
theorem p5SeedD5Sub_length : p5SeedD5Sub.length = 100 := rfl
theorem p5SeedD5Sub_packing :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 100 :=
  ⟨p5SeedD5Sub, p5CheckList_sound p5SeedD5Sub p5SeedD5Sub_check,
    p5SeedD5Sub_length⟩
```

No axiom declarations. `#print axioms` output is in `compile.log` and
`axioms.log`; every exported theorem depends only on subsets of
`{propext, Quot.sound}` (no `Classical.choice`, no `sorryAx`, no
`Lean.ofReduceBool`). The helper theorems not in the primary footer
(`p5Idx5_eq_finRange`, `p5MemIdx5`, `p5And_left`, `p5And_right`,
`p5Not_true`, `p5OkWith_spec`) are printed in `helper_axioms.log` and
appended to `axioms.log`.

## Proof idea

- `p5ConfNat a b` is a division-free cyclic-conflict test for digit values in
  `0..6`: raw absolute difference in `{0,1,6}`. Its equivalence to the
  canonical `p5Cyc 7 a.val b.val < 2` is proved by finite case analysis on
  `Fin 7` (`revert a b; decide`, 49 cases).
- `p5Z7ConflictB_iff` lifts that per-coordinate equivalence through
  `List.all`. Symmetry of `p5Cyc` on `Fin 7` gives symmetry of
  `p5Z7Conflict`; `p5Z7ConflictB_self` detects duplicate points because every
  point conflicts with itself.
- `p5CheckList_sound` is structural induction: `h1 : p5OkWith x xs = true`
  gives non-conflict of `x` with every tail point (one orientation, using
  symmetry for the other), and also `x ∉ xs` (else `x` would conflict with
  itself). Combined with the induction hypothesis on `xs`, this yields
  `S.Nodup` and pairwise non-conflict.
- The literal witness lists are `p5SeedD5Full` (all 367 points) and
  `p5SeedD5Sub` (first 100 points). The subset proof is kernel `decide`/`rfl`;
  no `native_decide`.

## What compiled / what did not (honest status)

Compiled (exit 0): all definitions, checker, all lemma/soundness proofs,
`p5SeedD5Sub_check`, `p5SeedD5Sub_length`, `p5SeedD5Sub_packing`, and the
full-data `#eval` receipts. This gives a genuine Lean theorem: the first 100
points of the seed form a `Z_7^5` packing of size 100 (4,950 pairs verified
by the kernel).

**Not completed: the full 367-point kernel theorem** `p5SeedD5_packing`
(67,161 pairs). An earlier full attempt (`attempt_full.lean`, default
options) failed after 9.16 s with:

```
maximum recursion depth has been reached
use `set_option maxRecDepth <num>` to increase limit
```

at the `p5SeedD5_check := by decide` line and at the 367-element list
`rfl`. The delivered `lq-p5-w18.lean` includes
`set_option maxRecDepth 1000000` and `set_option maxHeartbeats 0`, so the
syntactic recursion-depth limit is no longer the blocker. Per the lead's
timebox, the full-data run after raising those options was not completed.
Measured cost of the kernel-certified 100-point subset is 4,950 pairs
(8.84 s CPU / 102.94 s wall under heavy shared load); quadratic extrapolation
to 67,161 pairs is ~120 s CPU and ~23 min wall at the observed contention.
So the remaining blocker is kernel reduction time under shared-machine load,
not a known mathematical obstruction. The full 367-point data were checked
executably by `#eval` (result `true`), which is recorded as a receipt but is
**not** a proof.

`attempt_full.lean` is retained as an unverified attempt file; it is not part
of the certified deliverable. `gen_final.py` generates the full/subset Lean
families; `gen_deliverable.py` emits `lq-p5-w18.lean`; `helper_axioms.lean`
only prints axioms for helper lemmas; `eval_full.lean` gives the isolated
full-data `#eval` receipt. Other `.lean`/`.log` files (`Bench*`, `Opt*`,
`RowBench*`, `Test.lean`) are timing benchmarks from checker design and are
not deliverables.

## Blocker summary

1. Full 367-point kernel `decide` did not finish within the campaign
   timebox. The default recursion limit was hit at 9.16 s; with
   `maxRecDepth` raised the expected runtime (quadratic in list length,
   measured on 100 points under load average ~91–145) is on the order of
   tens of minutes wall time, so it was cancelled.
2. Deliverable status is therefore: 100-point subset kernel-certified
   (`p5SeedD5Sub_packing`), full 367-point data `#eval`-true only; full
   kernel theorem `p5SeedD5_packing` remains an open engineering target.
