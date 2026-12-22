# Phase100 p100-w1 (c7-e-w1): rigorous residual hyperplane mass bound H_W for B=n21,n24new,n30new

## Scope correction (PodV audit, accepted)
The literal quantity `max_{a notin rowspace(K_B)} P_B(a.y=0)` is **1**, not a useful bound:
`D_B` is the signed kernel of `K_B` and its F7-span `W=span_F7(D_B)` is a **strict** subspace of
`ker K_B`. Hence there exist `a notin rowspace(K_B)` with `a in W^perp`, giving `P_B(a.y=0)=1`.
Our own check (scripts/07, outputs/07_span_check.json) reproduces this exactly:

| B | n | rank K_B | dim W | dim ker K_B | deficiency dim(ker K_B)-dim W | D_B |
|---|---|---|---|---|---|---|
| n21 | 21 | 7 | 13 | 14 | 1 | 7721 |
| n24new | 24 | 8 | 14 | 16 | 2 | 22755 |
| n30new | 30 | 10 | 19 | 20 | 1 | 355543 |

Extra annihilator relations (not in rowspace K_B, vanishing on all D_B):
- n21 (1 relation): `[0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]` (matches PodV witness)
- n24new (2 relations): `[6,1,0,...,0]` and `[1,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,...]` (matches PodV witness)
- n30new (1 relation): `[0,0,0,0,0,1,0,0,0,0,0,0,0,1,0,0,1,4,5,0,0,4,1,0,0,0,0,0,0,0]` (matches PodV witness)

The correct residual object is therefore
`H_W(B) = max_{a : a|_W != 0} P_B(a.y=0) = 1 - min_{ell in W*\\{0}} P_B(ell.y != 0)`.
We prove this quantity exactly below. The literal `H_B=1` is not claimed and is not a rate counterexample:
any U with `U|_W=0` gives target 0 on every y in D_B and has **zero** gain.

## Exact D_B, Z_B, weights (outputs/01_build_B.json; scripts/01_build_B.py)
`p_B(y)=u^{wt(y)}/Z_B`, `u=1/(2cos(pi/7))=0.554958132087371191422194871006410481...`,
`Z_B=sum_{y in D_B} u^{wt(y)} = sum_w c_w u^w` with exact integer weight enumerators `c_w`:

- n21 (D=7721): Z=7.83219221816107049173674727921210151187...
  weights: 0:1, 3:2, 4:6, 5:12, 6:20, 7:44, 8:64, 9:140, 10:258, 11:372, 12:546, 13:698, 14:958, 15:1374, 16:1472, 17:1058, 18:510, 19:156, 20:28, 21:2.
- n24new = F2 mix A=n21,B=n3,j=0 (U[:,0]=-t*; D=22755): Z=10.5094734419566001830530413686876890753...
  weights: 0:1, 3:2, 4:8, 5:12, 6:26, 7:58, 8:84, 9:178, 10:318, 11:546, 12:876, 13:1266, 14:1852, 15:2500, 16:2998, 17:3156, 18:2980, 19:2574, 20:1866, 21:1000, 22:370, 23:78, 24:6.
- n30new = F2 mix A=n21,B=n9,j=5 (U[:,5]=-t*; D=355543): Z=18.9223990204113230301485334994009595689...
  weights: 0:1, 3:4, 4:6, 5:14, 6:30, 7:74, 8:130, 9:264, 10:542, 11:890, 12:1568, 13:2670, 14:4542, 15:7898, 16:12264, 17:17680, 18:24538, 19:31652, 20:38880, 21:46342, 22:50696, 23:47332, 24:35548, 25:20448, 26:8606, 27:2478, 28:418, 29:28. (no weight 30 rows)
All satisfy `K_B D_B^T = 0` (verified), rank K_B / dim W as in table, D_B negation-closed and exact signed kernel (n21 by `build_D_rref(K21)`; n24new/n30new by exact coset decomposition `build_explicit_D` / `build_D30new`; sizes match Phase95/94).

## Result: exact residual hyperplane mass
**Theorem (certified by exhaustive branch-and-bound, scripts/06_rigorous_HW.py):**
For every `B in {n21,n24new,n30new}` and every nonzero F7-linear functional `ell` on `W=span(D_B)`:
`P_B(ell.y != 0) >= 0.090918980026475056...` and the minimum is attained. Hence
`H_W(n21) = H_W(n24new) = H_W(n30new) = 0.909081019973524943912384905356844217631663199317480072795329741902229158096303...`
(exact to >70 digits; the three values agree in Decimal to all printed digits, an exact identity of the three pair distributions).
In particular `H_W <= 0.909081019973525 < H_thr12=0.9318242670595962837... < H_thr21=0.989459605723413...`.

Proof method (rigorous finite exhaustive computation; tiny search):
Choose a basis `b_1..b_d` of W from signed-kernel rows (greedy lowest weight). Write every
row `y_i = sum_j lam_{ij} b_j` over F7 (exact; `lam = y B^{-1}`). A functional on W is uniquely
determined by `t_j = ell(b_j) in F7`, and `ell(y_i)=lam_i . t`. Recursively assign `t_0..t_{d-1}`;
as soon as all nonzero coordinates of `lam_i` are assigned, its pair mass `2u^{wt(y_i)}/Z_B`
is added to the accumulated outside mass if nonzero. Prune when accumulated mass >= c.
At leaves the accumulated value equals the exact outside mass over all of D_B.
- With c=0.09: the only leaf below c is t=0 (zero functional). Nodes: n21 290, n24new 897, n30new 10316; nonzero leaves 0. Therefore every nonzero functional on W has outside mass >=0.09 (double precision; each leaf sum has <=3860 positive terms and exact minimum .090919, so rounding margin .000919 >> 1e-12).
- With c=0.090915: still only zero leaf.
- With c=0.09092: exactly 13 leaves = zero + 12 nonzero vectors = two projective lines x 6 scalars; best outside mass 0.090918980026475... .
- The optimal functional is attained by explicit ambient `a` (up to nonzero scalar):
  n21 `a=(0,6,0,0,0,0,6,0,...)` (= -(e1+e6); same line as e1+e6);
  n24new `a=(0,0,0,0,0,0,2,0,5,0,0,0,0,0,2,0,...)`;
  n30new `a=(0,0,0,0,0,0,0,0,0,0,0,0,2,0,5,0,0,0,0,0,2,0,0,0,0,0,0,0,0,0)`.
  Direct evaluation on all D_B rows gives q0=0.909081019973525..., outside=.090918980026475... in agreement with the DFS.
  Checked `a notin W^perp` and `a notin rowspace(K_B)`.

## Consequence for rank>=2 maps (corrected W-scope theorem)
Let outer `A in {n21,n12}` and `U: F7^{nB}->F7^{rA}`. Let gain
`G(U)=E_{y~D_B}[R_A(-Uy)-R_A(0)]`; additive baseline is `G(0)=0`.
Spectrum: `R_A(0)` is minimum; `R_A(+-t_A)=R_A(0)-delta_A`; every other coset has
`R_A(t)-R_A(0) >= loss_min_A > 0` (also for `+-2t_A,+-3t_A`).
Exact thresholds `c_A = delta_A/(delta_A+loss_min_A)` (scripts/05_thresholds.py, outputs/05_thresholds.json):
- A=n21: `delta21=0.000595336259903839194...`, `loss_min21=0.05588606702367638` (float; brief .0558860670236818), `c21=0.0105403942765868`, `H_thr21=0.9894596057234132`.
- A=n12: `delta12=0.003551895255437099902947...`, `loss_min12=0.048547218347668765641880...` (exact Decimal from spectrum argmin coset code 14), `c12=0.06817573294040371625466956457386325965555...`, `H_thr12=0.93182426705959628374533043542613674034445...`.

If `rank(U|_W) >= 2`, then `im(U|_W)` is not contained in the line span(t_A). Choose `beta` with
`beta(t_A)=0` and `beta o U|_W != 0`; set `a=U^T beta|_W != 0`. On `a.y != 0`, `-Uy notin span(t_A)`,
so loss >= `loss_min_A`; on `a.y=0`, gain <= `delta_A`. Therefore
`G(U) <= delta_A P(a.y=0) - loss_min_A P(a.y!=0) <= delta_A(1-c) - loss_min_A c`
at c=0.09:
- n21: `<= -0.004487990... < 0`
- n12: `<= -0.001137024... < 0`.
So **no U with rank(U|_W)>=2 can even match the additive baseline**, for all three B and both outers.

## rank(U|_W)<=1 (handled separately)
- `rank(U|_W)=0`: `Uy=0` for all y in D_B, gain exactly 0 (this includes the PodV literal-annihilator directions; harmless, not rate counterexamples).
- `rank(U|_W)=1`: `U|_W = t (x) ell` with `ell in W*` nonzero, `t != 0`.
  - If `t notin span(t_A)`: every nonzero target `-ell(y)t` is outside `span(t_A)`;
    `G(U) <= -loss_min_A P(ell.y!=0) <= -0.09 loss_min_A < 0`. Strictly negative.
  - If `t in span(t_A)\\{0}`: **in-span rank1 maps**. These are NOT bounded by H_W: the target is
    always in span(t_A) and gain is the 1-D coset functional
    `G_A(ell)=sum_{v=1}^6 P_B(ell.y=v)[R_A(c v t_A)-R_A(0)]`,
    which can be positive (the known single-column records). Ruling out an effective-p raise beyond
    p* from this family is the separate rank1/fixed-point question (Phase98/99 numerical search found
    no p>p*, best rank1 gain = baseline coordinate j10 = .0002957949011908 for A=n21; not proven
    uniformly here). We claim only: every improving U with rank(U|_W)>=2 is excluded; the only
    possibly improving maps are in-span rank<=1 effective rank1 maps.

## Files
- scripts/01_build_B.py: build/verify D_B, K_B, ranks, Z, weight enumerators -> outputs/01_build_B.json + D/wt/K npy.
- scripts/02_hw_search.py: heuristic H_W search (support<=2 exhaustive + hill/ILS/SA) -> outputs/02_hw_search.json.
- scripts/03_pattern_count.py: pattern-count exploration (superseded by 04/06; not needed for proof).
- scripts/04_lowcode_dp.py: low-pair syndrome DP exploration (did not scale; superseded by 06).
- scripts/05_thresholds.py: exact c12, H_thr12, c21 -> outputs/05_thresholds.json.
- scripts/06_rigorous_HW.py: **rigorous BnB certificate** + exact optimum/ambient a + Decimal outmass -> outputs/06_rigorous_HW.json.
- scripts/07_span_check.py: W^perp vs rowspace K_B, extra relations -> outputs/07_span_check.json.

Reproduce with:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_rigorous_HW.py`
(uses outputs/D_*.npy built by 01_build_B.py; ~10 s).
