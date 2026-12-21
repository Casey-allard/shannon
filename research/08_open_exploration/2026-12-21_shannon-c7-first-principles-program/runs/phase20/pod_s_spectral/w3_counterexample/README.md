# Pod S / W3 Phase 20 — counterexample search for Q_{C0*} < 0 (C0*≈.40488177)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-130, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase20/pod_s_spectral/w3_counterexample/` only |
| status | phase-20 complete; **no Q<0 at C0* found; min remains H/p_outer .002224761; H first-order tangent min +2.5146>0**; no SLSQP/second-order run; no B&B certificate |

## 0. Setup

Normalized tangent \(Q_{C0}(p)=1-\ln C_0-C_{\rm full}(p)/C_0-\text{target}(p)\). At the Phase19 common optimum
\[
C_0^\star=0.4048817698891116,\quad Q_{C0^\star}(H)=0.00222476113348,\quad Q_{C0^\star}(p_\mathrm{outer})=0.00222476113348
\]
(H and n6 p_outer tie at the minimax optimum). Goal: find any P3 or n6 point with Q_{C0*}<0; that would refute the tangent cubic Q_{C0*}≥0 on P3, not necessarily R_full≥0.

## 1. Known/evaluated Q at C0*

| point | Q_{C0*} |
|---|---:|
| H | **.002224761133** |
| p1 | .013350214758 |
| p2 | .161684483225 |
| p1³ | .607570691353 |
| p1⊗p2 | .463269210799 |
| uniform3 | .856718363490 |
| H×H | .150591718695 |
| **p_outer** | **.002224761133** |

All ≥0; minimum tie H/p_outer .002224761. p_t outer values from lead Phase18 stored C,T: t=.001 .150687, .01 .151492, .1 .154239, .5 .088448, 1 .002224808 — all positive, no dip.

## 2. H local analysis (P3 tangent cone)

Analytic gradient of Q (cubic) at H; tangent cone \(\{d\in\ker A:d_i\ge0\ \forall i\notin\mathrm{supp}(H)\}\), normalized \(\sum_{i\notin S}d_i=1\) (so \(\sum_Sd_i=-1\)). LP minimize \(\nabla Q(H)\cdot d\):
\[
\min \nabla Q(H)\cdot d = \mathbf{2.514626657775>0}\quad(\text{HiGHS optimal})
\]
with \(d\in\ker A\), \(\max|Ad|=7.3\times10^{-13}\). Thus **H is first-order optimal** in every feasible tangent direction of P3; no first-order descent direction. The minimizing normalized direction was saved (`d_H.npy`); along H+t d (feasible, residual ≤3.6e-14) Q increases: t=1e-4 .00247618, 1e-3 .00473492, .003 .00972845, .01 .02692572, .02 .05074341, .03 .07368885, .05 .11700703. R_full also increases (.08139→.15136); no negative ray.

No SLSQP/multistart/projected-gradient second-order optimization and no full Hessian at H were run in this window. Phase19 random scan (15 P3 LP vertices, 60 random convex mixtures, 7 coset lines) was evaluated at C0_H and all had intervals containing C0*; min Q over all those samples at C0* remains .002224761 (from H/p_outer); none negative. No random vertex/mixture was below H.

## 3. n6 search / gaps

* H×H Q=.150591719; p_outer Q=.002224761 (tie); p_t ray lead values all positive (above).
* C_full for nonproduct n6 mixtures/p_t with 0<t<1 otherwise is not stored in Phase18 sparse outputs; computing it requires re-running sparse evaluator with C_full accumulation (~minutes per support). No n6 negative Q found; no other kernels sampled.
* No separating direction/explicit dual/SOS certificate found; no interval B&B lower bound; sample-only evidence.

## 4. Files

* `scripts/01_qc0star.py` → `outputs/01_qc0star.json`, `outputs/d_H.npy` — known Q values, analytic gradient/tangent LP at H, feasible ray.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Evidence:** no Q(C0*)<0 found; min Q=.00222476113 at H and p_outer; H first-order local min (min directional derivative +2.5146); all sampled P3 points and p_t ray positive; H×H .15059. **Open:** second-order/global minimization, SLSQP from uniform/random vertices, C_full for n6 nonproduct mixtures, any explicit separating direction/dual certificate. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
