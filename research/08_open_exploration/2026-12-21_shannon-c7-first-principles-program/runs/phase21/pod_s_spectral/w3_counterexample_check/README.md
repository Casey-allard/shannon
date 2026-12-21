# Pod S / W3 Phase 21 — independent Q_C0* search/check on P3

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-132, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase21/pod_s_spectral/w3_counterexample_check/` only |
| status | phase-21 complete; **no Q_C0*<0 point found; min remains H/p_outer .002224761133**; SLSQP partial multistart all ≥H; no full Hessian/SOS certificate verified |

## 0. Target / evaluator

\(Q_{C0^*}(p)=1-\ln C_0^*-C_{\rm full}(p)/C_0^*-\)target, \(C_0^*=0.4048817698891116\). Copied sequential evaluator `seq_lib.py`; added qlib.py with analytic gradient and finite-difference checked along feasible P3 directions (errors ~1e-9 or smaller). Known Q values: H **.002224761133**, p1 .013350214758, p2 .161684483225, p1³ .607570691353, p1⊗p2 .463269210799, uniform3 .856718363490, H×H .150591718695, p_outer **.002224761133**. Min tie H/p_outer .002224761133.

## 1. H local / first-order check

Phase20 tangent LP recomputed/used: for analytic gradient \(\nabla Q(H)\), feasible cone \(\{d\in\ker A:d_i\ge0\ \forall i\notin\mathrm{supp}H\}\), normalized sum_out=1:
\[
\min\nabla Q(H)\cdot d=2.514626657775>0,\quad \max|Ad|=7.3\times10^{-13}.
\]
So H is first-order optimal in every feasible P3 tangent direction; along H+t d Q increases (.002476 at1e-4 →.117 at.05). Because the first-order slope is uniformly bounded below by +2.5146 on normalized cone directions, H is a strict local minimum for sufficiently small feasible steps (bounded Hessian); no full Hessian matrix computed. No negative direction at H.

## 2. SLSQP multistart (P3, full equality A p=b, bounds p≥0, analytic jac)

Completed before wrap:
| start | start Q | final Q | nit | sec | Ares | Rfull |
|---|---:|---:|---:|---:|---:|---:|
| H | .002224761 | **.002224761** |5|.57|9.1e-16|.08125121|
| uniform3 | .856718363 | .856718363 |1|.56|8.5e-16|2.11079823|
| random vertex1 | .492946815 | **.270833254** |20|12.61|feasible|.27695628|

- H start stays at H (local min); uniform is stationary (nit1, Q=.856718); random vertex1 descends .493→.270833 but remains far above H .002225. **No Q<0; no lower than H.**
- remaining starts (random vertex2, .95H+.05v1, .5H+.5v2) were not completed before wrap; multistart is partial (3 starts).

## 3. Sample coverage / n6 / SOS

- Phase19 scan (15 P3 LP vertices,60 convex mixtures,7 coset lines) all had Q>0; at C0* min over samples remains .002224761 (H/p_outer); all their intervals contain C0*. No negative sample.
- n6: H×H .150591719; p_outer .002224761 tie; lead's p_t ray positive (t=.001 .150687, .01 .151492, .1 .154239, .5 .088448, 1 .002224808). Other nonproduct n6 C_full not stored/recomputed (gap); no n6 negative.
- SOS/Handelman: lead reports w1 restricted41 LP infeasible and full586 assembly underway via w4 orbit data. No candidate dual/SOS certificate was provided to me; **not independently verified here**. No separating direction found.

## 4. Files

* `scripts/seq_lib.py`, `scripts/qlib.py` — evaluator + analytic gradient.
* `scripts/02_slsqp.py` → `outputs/02_slsqp.json`, `outputs/slsqp_best.npy` (best start H).
* `outputs/01_phase21_summary.json` — compact summary with Phase20 known values and completed SLSQP runs.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Evidence:** no Q_{C0*}<0 point; min Q=.002224761 at H and p_outer; H first-order local min (min derivative +2.5146); SLSQP from H/uniform/random vertex1 all ≥.002224761 (random local .27083); all Phase19 samples and p_t positive. **Open:** remaining SLSQP starts/global optimization, full Hessian, n6 C_full for nonproduct mixtures, independent dual/SOS certificate verification. No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
