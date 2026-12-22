# Phase 42 synthesis — P4/P5 LP vertices; invalid w4 P4 values corrected

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-42 ledger: 30 entries, **0 solution claims**.

## P4 vertices obtained; no drop

P4 has 2401 variables, rank 625.  Random-objective HiGHS vertices were
obtained (Pod E w1 30/30, Pod S w1/w2 26 vertices); all have support
623–625 and are feasible/optimal.

- Best P4 vertex R2 `+.904327573585` (saved sparse vertex);
  best P4 vertex R_phi `+1.116781015249` (Pod S trial18).
- All P4 vertex R2 range `.904–1.042`, R_phi `1.118–1.225`.
- Known n4 line crystal: R2 `.784850622`, R_phi `.892423554`.
  Prior n4 product H×p1: `.345214237` / `.480447595`.

So all random P4 vertices are worse than known n4 crystals; no drop.
Also corrected: p1^4 is R2 `1.055852105`, R_phi `1.311827729`,
not `.8199996` (that is R_J/R_full).

## P5

No P5 LP vertex was obtained (HiGHS timeouts at 25–180 s).  P5 known line
crystal: R2 `1.488450033`, R_phi `1.632356445`; prior product minima
H×p2: `.392719957` / `.584176014`.  P5 random-vertex sampling remains open.

## Critical correction: w4 P4 values were invalid

Pod E w4’s P4 evaluator used adjacency entries `1` instead of `u1·A`,
missing the `u1` factor.  That inflated `E[a]`/target by `1/u1` and gave
artificial values R2 `.215`, R_phi `.412254`.  Pod V independently
reproduced and corrected them: the six w4 vertices have R2
`.9783–.9999`, R_phi `1.181–1.202`, R_J `.832–.847`.

Therefore the claimed `R_phi=.412254<n9` is **false and retracted**.  Pod E
later ran w5 (PASS5/5), resolved the discrepancy in favor of w1, and patched
its root documents accordingly.  No below-n9 counterexample exists.  P5 also has zero vertices, so the
sampling gap is not negative evidence.

No R2/R_phi≤0 or below-target value; no all-n proof.
