# lq-p5-w11 — master blow-up theorem (`master_blowup`)

## Task

Self-contained pure Lean 4.32.2 (`import Init`, `import Init.Omega`, no Mathlib/Std)
formalization of the end-to-end lower-bound engine:

- a resolution-`q` rational torus packing of `M` points in dimension `d`
  certifies `ThetaGe M d`, i.e. `Θ(C7) ≥ M^(1/d)`;
- the discrete `Z_7^d` version;
- the rational/decimal forms `ThetaGeRat a b d` (`a^d ≤ M b^d`).

Working directory:
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w11/`.

## Canonical definitions (WORKER_BRIEF §3, `namespace Pod5`)

`p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`, `Z7Point`,
`p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat` are copied verbatim from
WORKER_BRIEF §3.  Additional internal definitions:

- `floorMap q d : TorusPoint q d → Z7Point d`, `x ↦ fun i => (x i).val / q`;
- `z7Prod x y : Z7Point (d+e)` (coordinate concatenation via `Fin.addCases`);
- `z7ProdList S T : List (Z7Point (d+e))` (Cartesian product list via `flatMap`).

## Headline theorems (all compiled)

- `Pod5.p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q) {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) : ThetaGe S.length d`
- `Pod5.p5Master_z7_to_thetaGe {d : Nat} {S : List (Z7Point d)} (hS : p5Z7Packing d S) : ThetaGe S.length d`
- `Pod5.p5Master_torus_to_thetaGeRat {q d a b : Nat} (hq : 0 < q) (hb : 0 < b) {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d`
- `Pod5.p5Master_z7_to_thetaGeRat {d a b : Nat} (hb : 0 < b) {S : List (Z7Point d)} (hS : p5Z7Packing d S) (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d`

## Supporting theorems (all compiled)

- `p5Cyc_self`, `p5Cyc_of_le`, `p5Cyc_of_ge`: closed forms of the cyclic distance.
- `p5Cyc_floor_abstract`, `p5Cyc_floor_lemma`: the floor lemma. For `q > 0`,
  `p5Cyc 7 (u/q) (v/q) < 2 → p5Cyc (7q) u v < 2q`.
- `floorMap_inj_on`: on a torus packing, `floorMap` is injective.
- `torus_to_z7_packing`: `S.map (floorMap q d)` is a `Z_7^d` packing of the same length.
- `z7Prod_fst`, `z7Prod_snd`: coordinate projections of the product point.
- `z7ProdList_length`: length is `S.length * T.length`.
- `z7ProdList_nodup`, `z7ProdList_noconflict`, `z7ProdList_packing`:
  Cartesian product of two `Z_7` packings is a packing in the summed dimension.
- `z7_to_thetaGe`: induction on `k` turning one packing of size `M` in dimension
  `d` into packings of size `M^k` in dimension `d*k` (base `k=0`: singleton in
  dimension `0`; step: `z7ProdList` with the base packing).
- `thetaGe_to_rat`: exponent arithmetic; raising `a^d ≤ M b^d` to the `k`-th power
  and using `Nat.pow_mul`, `Nat.mul_pow` yields `ThetaGeRat a b d`.

## Proof roadmap realized

(i) floor map + floor lemma → `torus_to_z7_packing`;
(ii) Cartesian-product list and packing → `z7ProdList_packing`;
(iii) induction on `k` → `z7_to_thetaGe`;
(iv) exponent arithmetic → `thetaGe_to_rat`, then the four headlines.

## Compilation and axioms

Command (run from this directory):

```
/opt/homebrew/bin/lean lq-p5-w11.lean > compile.log 2>&1
```

Exit code: **0** (see `exit_code.txt`, `compile.log`).  The compile log contains
no warnings, no errors, no `sorry`.  Forbidden constructs (`sorry`, `admit`,
`axiom`, `native_decide`, `unsafe`, `partial`) do not occur in the file.

`axioms.log` contains all 19 `#print axioms` lines.  Every theorem depends only
on a subset of `{propext, Classical.choice, Quot.sound}`:

- `p5Cyc_self`, `p5Cyc_of_le`, `p5Cyc_of_ge`, `z7Prod_fst`, `z7Prod_snd`,
  `z7ProdList_length`, `z7ProdList_nodup`: `[propext, Quot.sound]`;
- `thetaGe_to_rat`: `[propext]`;
- all remaining theorems (including the four headline master theorems):
  `[propext, Classical.choice, Quot.sound]`.

No `sorryAx`, no `Lean.ofReduceBool`, no `Lean.trustCompiler`.

## What compiled / what did not

Everything requested compiled in the single file `lq-p5-w11.lean`.  No part was
left unproved; there are no blockers, no `sorry`, and no axioms beyond the
allowed three.  Scope note: the theorem is a conditional engine — it turns a
verified packing witness (torus rational or discrete `Z_7^d`) together with the
exact inequality `a^d ≤ S.length * b^d` into the certified asymptotic statement
`ThetaGe`/`ThetaGeRat`.  Producing such a witness (the numeric search) is the
task of the other pods and is not claimed here.

## Files

- `lq-p5-w11.lean` — complete self-contained Lean 4.32.2 source.
- `compile.log` — exact stdout+stderr of the final compile.
- `axioms.log` — extracted `#print axioms` lines.
- `exit_code.txt` — shell exit status of the final compile (0).
- `submission.json` — machine-readable claim summary.
- `README.md` — this file.
