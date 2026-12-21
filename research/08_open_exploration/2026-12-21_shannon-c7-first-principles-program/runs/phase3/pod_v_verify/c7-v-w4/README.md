# c7-v-w4 — Phase-3 independent Q_H audit (Pod L root + other phase3 pod material)

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-65`
Window 2026-12-21 14:17–14:30 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 19 candidates (`L3-01..L3-18`, `E3-01`): claims, checks, verdicts, gaps |
| [submission.md](submission.md) | full phase-3 audit report (receipts, verdict table, corrections) |
| `scripts/audit_lifts.py` | verify 20/4/80 sets and 980/27440-word C7^6/C7^9 lifts (exact coordinates, distinctness, zero conflicts, rates) |
| `scripts/audit_q2_21set.py` | independently decode/verify w1 21-set in Q² |
| `scripts/audit_lift1029.py` | build+verify 1029-word C7^6 lift of 21-set |
| `scripts/audit_lift28812.py` | build+verify 84-set Q³ and 28812-word C7^9 lift |
| `scripts/audit_alphaQ2_bound.py` | verify ω(Q)=8, affine group 294, coverage 48, α(Q²)≤24 proof |
| `scripts/audit_alphaQ2_23.py` | independently enumerate 1379 maximal cliques and solve 49-var row-fibre ILP → upper 23 |
| `scripts/audit_reduction.py` | quotient map/kernel/fibers, B2⊂S_H, conditional directions |
| `outputs/` | captured stdout of all checks |

## FINAL ANSWER
**No complete proof, no equality `Theta(Q)=theta(Q)`, no strict upper bound
`Theta(Q)<theta(Q)` or `Theta(C7)<theta` in audited phase-3 Q_H material.**
Q_H theta-tightness remains **OPEN**; corridor unchanged
`3.2588407547461085 < Theta(C7) <= 3.3176672073940954`.

**New rigorous finite phase-3 results (independently reproduced):**
- **`21 <= alpha(Q_H^2) <= 23`** (`alpha(G') in [20,22]`); exact open `{21,22,23}`.
  Lower: verified 21-set (my check: 21 distinct, 210 pairs, 0 conflicts).
  Upper 23: all 1379 maximal cliques of Q (49 size8 +1330 size7), row-fibre integer LP
  max 23 (LP 24.5), my independent Bron–Kerbosch + HiGHS reproduction; lead reproduced.
  Upper 24 (w3 row-fibre+8-clique orbit) valid but superseded.
- **1029-word C7^6 lift** of 21-set: exact zero conflicts, rate `3.177380523663`
  (< B by .08146, < theta by .14029; beats phase-2 980 lift; best Q_H-derived only).
- **84-set Q³, 28812-word C7^9 lift**: zero conflicts, rate `3.129739248837` (< B).
- `sqrt21=4.582575694956 <= Theta(Q) <= theta(Q)=5.216754752740535`.
- **Lead exact-24 MILP claim REFUTED/RETRACTED:** only 98 fibre constraints, no Q² edge
  constraints; S of 24 points has **76 conflicts**; objective 24 is only fibre relaxation;
  lead retracted 14:22:47; JSON has RETRACTED:true. Not a code/bound.
- **No strict upper bound:** theta/theta'/Delsarte equal theta(Q); fractional Haemers only
  `sqrt21<=Theta(Q)<=H_f<=6.125`; θ(G') SDP unsolved; ω(G')=64 blocks clique cover <26.
- **Conditional logic:** one-way `Theta(Q)=theta(Q) ⇒ Theta(C7)=theta`, and contrapositive
  `Theta(C7)<theta ⇒ Theta(Q)<theta(Q)` valid. Converse equality is NOT established.
  Final root P3-12 updated to one-way ("converse not established"); earlier `<=>` draft fixed.
- Finite-level δ₂≥1−23/θ(Q)²=0.15486>0; NOT a Theta upper bound (alpha not submultiplicative).
- Pod E phase3 directory empty; TRMI(1/8) open as phase 2; EOH not revived.
  Weighted-C5 remains NOT A PROOF ROUTE; no revival. See `submission.md`.
