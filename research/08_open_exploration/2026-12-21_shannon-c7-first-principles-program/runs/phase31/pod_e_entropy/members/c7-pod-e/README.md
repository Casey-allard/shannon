# c7-pod-e — Phase 31 lead (H-periodic coset simplex at n9 best-R2 plane: all342 pairwise minima at vertices; R2 .006290758767/Rphi .516431574789 positive; dense simplex above; full SLSQP uncompleted)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-161` · **Phase:** 31 (goal round 30)
**Roster unchanged 6:** `c7-pod-e` + `c7-e-w1..w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-161; created phase-31 dir + `PHASE31_BRIEF.md`; reactivated
   same five workers for H-periodic coset-simplex optimization.
2. K n9 best-R2 rows (4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3);
   H=K⊥117649, quotient343; p_q(x)=q(Kx)/|H|∈P9 all q. All343 vertices:
   R2 .006290758767102833,Rphi .5164315747890063,RJ−.020822570099733,
   Rfull .003175785,H−L .882103906111. Corrected Rphi attribution: THIS K
   .516431575; global .429682791 different plane.
3. Correct X-averaged quotient evaluator (row s weights q(s+Kd)W_d/Z0,
   Z0 constant 2.41597735261586; uniform q R2 6.332394697/Rphi6.659396020).
   w2 ALL342 pairwise mixtures 19,494 evals: no R2/Rphi≤0; minima all at
   vertices; max R2 1.001204752295 g(3,5,6)t.5; max Rphi1.361423107694
   g(1,0,0)t.5.
4. w4 partial full-simplex: 8 dense Dirichlet R2 3.94–6.09/Rphi4.39–6.44;
   5 vertex perturbations eps.02–.5 R2 .1518–3.378/Rphi .6876–3.8696 all
   above vertex; SLSQP/projected multi-start NOT completed. w5 PTC PASS4/4
   docs present; all w1–w5 docs present.
5. Synthesized `PHASE31_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`,
   `ROSTER.json`, `POD_REPORT.md/json`, `outputs/lead_phase31_summary.json`.

## Outcome

- **All342 pairwise mixtures: minima at vertices; no R2/Rphi≤0. Dense
  simplex samples above vertex; full multi-start SLSQP uncompleted; no
  proof/negative. R2/Rphi remain live; no unconditional Theta bound.**

## Files

`README.md`, `submission.json`, `outputs/lead_phase31_summary.json`.
Root: `PHASE31_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `PHASE31_BRIEF.md`.
