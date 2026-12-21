# p1c-w2 — PO-2 stop note

**Status: STOPPED ON LEAD ORDER (2026-12-20 19:25 EST). No further PO-2 work started.**

The PO-2 object `P2-W22-MS-QUAD-47` was refuted by the lead via the Gate v7 monotonicity violation on `P6 <= Kbar3`; per the lead's STOP instruction I halted the quadratic-form / copositive angle immediately and did not write a runnable script or output for Round 2.

## State at stop

The directory `runs/round2/po2_msquad/contrib/p1c-w2/` contains only this note and `submission.json`. No Round-1 artifacts were modified. No counterexample to strong-product submultiplicativity was certified before the stop; intermediate exploratory computations were in-memory only and are not claimed as results.

Brief provenance of the work before the stop (not a claim beyond the lead's refutation):
- Derived the exact face/support characterization for `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`: for nonempty support `S`, the interior stationary point is `x_S = M_S^{-1}1 / (1^T M_S^{-1}1)` (`M_S=I+(4/7)A_{G[S]}`), giving candidate value `1/(1^T M_S^{-1}1)` when `x_S>0`; hence `q(G)=min_S 1/(1^T M_S^{-1}1)` with the positive-solution candidates.
- Reproduced exact rational `q` values for small graphs (e.g. `q(P4)=61/140`, `q(C5)=3/7`, `q(C7)=61/201`, `q(Cbar7)=61/140`, `q(P6)=61/201`, `q(C9)=61/262`, `q(Pet)=1/4`, `q(C5_sq)=11/56`) and found no violation among tested small named pairs before the stop.
- All work stopped on the lead's order following the P6 <= Kbar3 monotonicity refutation.
