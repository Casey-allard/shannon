# W3 Phase-20 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-130, tree-6be26c8968d658d3). **Scope:** only `runs/phase20/pod_s_spectral/w3_counterexample/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Target / known values

Q_{C0*}(p)=1−lnC0*−C_full/C0*−target, C0*=.4048817698891116. Evaluated:
H **.002224761133**; p1 .013350214758; p2 .161684483225; p1³ .607570691353; p1⊗p2 .463269210799; uniform3 .856718363490; H×H .150591718695; **p_outer .002224761133** (tie). p_t outer lead values positive: t=.001 .150687, .01 .151492, .1 .154239, .5 .088448, 1 .002224808. All ≥0; min tie H/p_outer .002224761.

## H first-order tangent analysis (P3)

Analytic gradient of cubic Q at H; tangent cone {d∈ker A, d_i≥0 outside supp(H)}, normalized sum_out d=1 (sum_S d=−1). LP:
\[
\min \nabla Q(H)\cdot d = \mathbf{2.514626657775>0}\quad(\text{HiGHS optimal}),
\]
with max|Ad|=7.3e-13. **H is first-order optimal** in every feasible P3 direction; no first-order descent. Along feasible ray H+t d (saved d_H.npy; residual≤3.6e-14): Q t=1e-4 .00247618, 1e-3 .00473492, .003 .00972845, .01 .02692572, .02 .05074341, .03 .07368885, .05 .11700703; R_full .08139→.15136; no negative ray. H local min to first order.

## Sample coverage / gaps

- Phase19 random scan (15 P3 LP vertices,60 convex mixtures,7 coset lines) all have Q(C0_H)>0 and intervals containing C0*; at C0* min over all those samples remains .002224761 (H/p_outer); none below H or negative.
- No SLSQP/multistart/projected-gradient second-order optimization and no full Hessian run; no interval B&B bound; no explicit separating direction/dual/SOS certificate found.
- n6: H×H .150591719, p_outer .002224761, lead p_t ray positive; C_full for nonproduct n6 mixtures/p_t (0<t<1) not stored in Phase18, not recomputed (gap); no n6 negative found.
- **No Q_{C0*}<0 point found; min L found=.002224761133** (margin tiny); this is sample/local evidence only, not proof Q≥0 on P3.

## Files

- `scripts/01_qc0star.py` → `outputs/01_qc0star.json`, `outputs/d_H.npy`
- `README.md`, `submission.md`

## Verdict / gaps

**Evidence:** no negative Q at C0*; min=.002224761 at H and p_outer; H first-order local min (min directional derivative +2.5146); all sampled P3 points and p_t ray positive; H×H .15059. **Open:** second-order/global search (SLSQP/projected gradient), n6 C_full for nonproduct mixtures, explicit separating direction/dual certificate, B&B. No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.
