# c7-e-w1 (p100-w1) submission — Phase100

**Status: COMPLETE (rigorous residual H_W bound + exact D/Z + rank>=2 no-gain theorem; rank<=1 scoped separately).**

## Scope correction (accepted PodV audit)
Literal `H_B=max_{a notin rowspace(K_B)}P_B(a.y=0)=1`, since `W=span(D_B)` is strictly smaller than `ker K_B` (deficiencies n21 1, n24new 2, n30new 1; extra annihilator relations reproduced in `outputs/07_span_check.json`, matching PodV witnesses). Correct residual object is `H_W=max_{a|_W != 0} P_B(a.y=0)`. Degenerate directions `a in W^perp\\rowspace(K_B)` give zero target for every y in D_B and zero rate gain.

## Exact data
| B | n | D_B size | rank K_B | dim W | Z_B (Decimal) |
|---|---|---|---|---|---|
| n21 | 21 | 7721 | 7 | 13 | 7.8321922181610704917... |
| n24new | 24 | 22755 | 8 | 14 | 10.509473441956600183... |
| n30new | 30 | 355543 | 10 | 19 | 18.922399020411323030... |

Exact integer weight enumerators and `K_B D^T=0` verifications in `outputs/01_build_B.json`.

## Certified bound
`scripts/06_rigorous_HW.py`: exhaustive branch-and-bound over all functionals on W (basis from low-weight signed-kernel pairs; prune once determined pair mass >= c).
- c=0.09: only zero functional survives (nonzero leaves 0; nodes 290/897/10316 for n21/n24new/n30new).
- c=0.090915: still only zero leaf.
- c=0.09092: exactly two projective optimal lines, min outside mass **0.09091898002647505608761509464315578236833680068251992720467025809777...** (identical for all three B to >70 digits).
Therefore **H_W = 0.909081019973524943912384905356844217631663199317480072795329741902229158096303...** for all three B. Hence `H_W <= .90908102 < H_thr12=.9318242670595963 < H_thr21=.9894596057234132`.

## Thresholds (exact)
- A=n21: c21=.0105403942765868, H_thr21=.9894596057234132.
- A=n12: delta12=.003551895255437099902947..., loss_min12=.048547218347668765641880... (exact Decimal, argmin coset code 14), c12=.0681757329404037162546695645738632596555..., H_thr12=.9318242670595962837453304354261367403444....

## rank>=2 no-gain
If `rank(U|_W)>=2`, choose beta with beta(t_A)=0 and `a=U^T beta|_W != 0`; gain `G(U) <= delta_A(1-c)-loss_min_A*c` at c=.09 = **-0.004487990** (A=n21), **-0.001137025** (A=n12), both <0. So no rank>=2 restriction can match additive baseline.

## rank<=1
- rank 0: gain 0.
- rank 1 with `t notin span(t_A)`: strictly negative (`<= -loss_min_A*0.09`).
- rank 1 with `t in span(t_A)`: in-span effective rank1 family, possibly positive gain (known single-column records); not bounded by H_W; p-raise beyond p* for this family is separate (Phase98/99 numerical search found no p>p*; no uniform proof here).
