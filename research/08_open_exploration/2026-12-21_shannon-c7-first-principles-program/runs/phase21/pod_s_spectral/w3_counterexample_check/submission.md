# W3 Phase-21 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-132, tree-6be26c8968d658d3). **Scope:** only `runs/phase21/pod_s_spectral/w3_counterexample_check/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Independent Q search/check at C0*=.4048817698891116

Q_{C0}(p)=1−lnC0−C_full/C0−target. Known values: H **.002224761133**, p1 .013350214758, p2 .161684483225, p1³ .607570691353, p1⊗p2 .463269210799, uniform3 .856718363490, H×H .150591718695, p_outer **.002224761133**. Evaluator/gradient finite-difference checked along feasible P3 directions.

### H local/first-order
Feasible tangent LP at H (analytic gradient, d∈kerA, d_out≥0, sum_out d=1): min ∇Q(H)·d=**2.514626657775>0**, max|Ad|=7.3e-13. H is first-order optimal every feasible direction; along H+td Q rises .002476(1e-4)→.117(.05). Uniform positive slope lower bound ⇒ strict local min for small steps; no full Hessian computed; no negative direction.

### SLSQP multistart (full P3 equality A p=b, p≥0, analytic jac)
| start | start Q | final Q | nit | sec | Ares | Rfull |
|---|---:|---:|---:|---:|---:|---:|
| H | .002224761 | **.002224761** |5|.57|9.1e-16|.08125121|
| uniform3 | .856718363 | .856718363 |1|.56|8.5e-16|2.11079823|
| random vertex1 | .492946815 | **.270833254** |20|12.61|feasible|.27695628|

H stays local min; uniform stationary; random vertex1 descends to .270833 (>>H .002225). **No Q<0; no lower than H.** Remaining 3 starts (random vertex2, .95H+.05v1, .5H+.5v2) not completed before wrap — multistart partial.

### Coverage / n6 / SOS
- Phase19 sample (15 P3 vertices,60 mixtures,7 coset lines) all Q>0; min at C0* remains .002224761 (H/pouter); all intervals contain C0*.
- n6: H×H .150591719; p_outer .002224761; lead p_t positive (.150687,.151492,.154239,.088448,.002224808). Other nonproduct n6 C_full not stored/recomputed (gap); no negative.
- SOS/Handelman: lead reports restricted41 LP infeasible, full586 assembly via w4 underway; no candidate certificate provided to me, **not independently verified**; no explicit separating direction found.

## Files

- `scripts/seq_lib.py`, `scripts/qlib.py`, `scripts/02_slsqp.py`
- `outputs/02_slsqp.json`, `outputs/slsqp_best.npy`, `outputs/01_phase21_summary.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Evidence:** no Q_{C0*}<0 point; min Q=.002224761 at H/p_outer; H first-order local min (+2.5146); SLSQP H/uniform/random1 all ≥H; Phase19 samples and p_t positive. **Open:** remaining SLSQP starts/global minimization, full Hessian, n6 C_full for nonproduct mixtures, independent SOS/dual verification. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
