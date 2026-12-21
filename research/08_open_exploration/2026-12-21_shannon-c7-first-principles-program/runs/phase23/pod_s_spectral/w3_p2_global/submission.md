# W3 Phase-23 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-137, tree-6be26c8968d658d3). **Scope:** only `runs/phase23/pod_s_spectral/w3_p2_global/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. Numeric only.

## Known P2 points (C0*=.4048817698891116)

| point | C_full | target | R_full | Q | support |
|---|---:|---:|---:|---:|---:|
| p2 | .6129735246 | .2285188583 | .2609146756 | **.161684483225** |21|
| p1² | .5037270113 | .2757209952 | .4099998068 | .384305592146 |25|
| uniform2 | .1317646010 | .6195394524 | 1.4071988216 | .959181030001 |49|

p2 matches assignment .161684. No exact rational/algebraic certificate; p2 numeric phase8 vertex.

## P2 sample / vertices / mixtures

- 300 random LP vertices: support distribution **{23:14,24:36,25:250}**; Q range **.181451642–.441192047**; min-Q vertex support23; min-support23 vertex Q=.223077114. All >p2 .16168448. Known p2 support21 is special; random objectives did not hit it.
- 300 random convex mixtures (p2,p1²,uniform2+20 vertices): Q range **.195562616–.959163825**, all above p2.
- **No Q<0 and no point below p2 found.** No exhaustive P2 vertex enumeration; sample-only.

## SLSQP multistart (P2 equality A p=b, p≥0, analytic gradient)

p2 final **.161684483** (nit1); p1² .384305592 (1); uniform2 .959181030 (1); random vertices final .20833341,.34637188,.27702062,.19417568,.18467789,.22576004 (all ≥p2). No solution below p2; no Q<0.

## Hessian/local at p2

- Numerical Hessian projected to unrestricted tangent ker A2 (dim24): all 24 eigenvalues negative (min −59.9064,max −5.94039). But p2 is boundary support21; many negative directions are infeasible (p_i<0 outside support).
- Feasible tangent-cone LP at p2 (d∈kerA, d_i≥0 outside support, sum_out d=1): **min ∇Q(p2)·d=+1.697155891>0** (HiGHS optimal). p2 is a strict first-order local min on P2 boundary; negative unrestricted Hessian does not yield feasible descent.

## Verdict / gaps

- **No Q<0; no point below p2 .1616844832 in 300 vertices, 300 mixtures, 9 SLSQP starts.** p2 sampled P2 min; uniform2 sampled max .95918103 among known/random; no global proof.
- p2 first-order feasible tangent margin +1.69716>0; p1²/uniform2 stationary; boundary blocks unrestricted negative Hessian.
- Open: exhaustive vertex enumeration/global proof; exact/algebraic p2; all-point P2 Q≥0 certificate. No w5 candidate.
- No finite-only Θ claim; corridor \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) unchanged.

## Files

- `scripts/seq_lib.py`, `scripts/01_p2_search.py` → `outputs/01_p2_search.json`, `p2_lp_minQ.npy`
- `scripts/02_p2_cone.py` → `outputs/02_p2_cone.json`
- `README.md`, `submission.md`
