# Pod S / W3 Phase 23 — P2 global/local search for Q_C0* ≥ 0

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-137, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase23/pod_s_spectral/w3_p2_global/` only |
| status | phase-23 complete; **no Q<0 and no point below p2 (.1616844832) found; p2 remains sampled min, first-order local min on boundary (+1.69716)** |

## 0. Definitions / known points

\(Q_{C0^*}=1-\ln C_0^*-C_{\rm full}/C_0^*-\)target on P2 (49 vars, dim24), \(C_0^*=.4048817698891116\), \(m=\vartheta^{-2}\). Computed independently with copied sequential evaluator:

| point | C_full | target | R_full | Q(C0*) | support |
|---|---:|---:|---:|---:|---:|
| **p2** (phase8 best n2 vertex) | .6129735246 | .2285188583 | .2609146756 | **.161684483225** | 21 |
| p1² | .5037270113 | .2757209952 | .4099998068 | .384305592146 | 25 |
| uniform2 | .1317646010 | .6195394524 | 1.4071988216 | .959181030001 | 49 |

(p1 n1 not in P2: Q=.0133502148.) p2 value matches assignment; no exact rational/algebraic certificate for p2 (phase8 numerical vertex, residual ~1e-15).

## 1. P2 LP vertices / faces / random points

* **300 random LP vertices** (HiGHS random objectives): support distribution **{23:14, 24:36, 25:250}**; Q range **.181451642–.441192047**; min-Q vertex Q=.181451642 (support23); max-Q vertex support25; min-support23 vertex Q=.223077114. All vertices Q>p2 .16168448. (Known p2 support21 is a special low-support vertex not hit by these random objectives.)
* **300 random convex mixtures** of p2,p1²,uniform2 + first20 random vertices: Q range **.195562616–.959163825**, all strictly above p2. No point below p2.
* No Q<0 and no point below p2 found in 300 vertices+300 mixtures. No exhaustive P2 vertex enumeration; sample-only.

## 2. Multistart SLSQP (full P2 equality A p=b, bounds p≥0, analytic gradient)

| start | start Q | final Q | nit | R_full | support |
|---|---:|---:|---:|---:|---:|
| p2 | .161684483 | **.161684483** |1|.260914676|21|
| p1² | .384305592 | .384305592 |1|.409999807|25|
| uniform2 | .959181030 | .959181030 |1|1.407198822|49|
| random_vertex_0 | .385669 | .20833341 |8|.2683289|25|
| random_vertex_1 | .346372 | .34637188 |1|.3615436|25|
| random_vertex_2 | .322350 | .27702062 |4|.3153670|25|
| random_vertex_3 | .278586 | .19417568 |3|.2607946|25|
| random_vertex_4 | .392704 | .18467789 |4|.2489314|25|
| random_vertex_5 | .364576 | .22576004 |3|.2829958|25|

All SLSQP solutions ≥p2; p2/p1²/uniform2 are stationary (nit1). No Q<0; no point below p2.

## 3. Hessian/local at p2

Numerical finite-difference Hessian of normalized Q at p2, projected to full tangent ker A2 (dim24): eigenvalues all negative (min −59.9064, max −5.94039, 24/24 negative). This is the unrestricted affine tangent; **p2 is a boundary vertex (support21)** and many negative directions leave the feasible cone (would require p_i<0 outside support).

Feasible tangent-cone LP at p2: \(d\in\ker A,\ d_i\ge0\ \forall i\notin\mathrm{supp}(p2)\), normalized \(\sum_{\text{out}}d_i=1\):
\[
\boxed{\min \nabla Q(p2)\cdot d = +1.697155891>0}\qquad(\text{HiGHS optimal}).
\]
Thus p2 is a strict **first-order local minimum on P2** in every feasible boundary direction (positive slope margin); negative unrestricted Hessian does not produce feasible descent. No full feasible-cone Hessian needed for local min at first order; no lower point found.

## 4. Verdict / gaps

* **No Q<0; no point below p2 .1616844832 in 300 vertices, 300 mixtures, and 9 SLSQP starts.** p2 is sampled P2 minimum; uniform2 sampled max .95918103 among known/random points; no global optimality proof.
* p2 first-order feasible tangent margin +1.69716>0; p1²/uniform2 stationary; Hessian at p2 negative on unrestricted tangent but boundary cone blocks descent.
* Open: exhaustive P2 vertex enumeration/global proof; exact/algebraic value of p2; P2 Q≥0 all-point certificate. No candidate for w5.
* No finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).

## 5. Files

* `scripts/seq_lib.py` — copied sequential evaluator.
* `scripts/01_p2_search.py` → `outputs/01_p2_search.json`, `p2_lp_minQ.npy`, `p2_slsqp_best.npy` (if best saved) — known points, vertices, mixtures, SLSQP, Hessian.
* `scripts/02_p2_cone.py` → `outputs/02_p2_cone.json` — first-order feasible tangent LP at p2.

Pinned runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.
