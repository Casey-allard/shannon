# Pod E — Phase 23 brief (goal round 22): exact/analytic R_J or B2 positivity on n=2 u1 face P2

**Program:** Shannon C7 first-principles program · **Phase:** 23 (goal round 22)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-138` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase23/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Attempt **exact/analytic positivity of `R_J` or `B2` on the n=2 u1 face
`P2=ker R_2∩Δ` (affine dimension 24, 49 variables)**, or find a **certified
counterexample**. May use n2 vertex structure / SOS / interval certification /
exact algebraic values. Deliver PHASE23_RESULTS/blocker/ledger. No unconditional
Theta claim; EOH out of scope.

## Known P2 facts/values

- `W=θ^{-1}J+R`, `W^{⊗2}p=θ^{-2}1` on P2; affine dim `7²−5²=24`; support
  sizes up to49; vertices include p2 nonlinear support21 and p1² support25
  (and uniform non-vertex); enumerate/find all P2 vertices if possible.
- `q_i=Pr_q(Y_i·|X,Y_<i)`; `C_i=Σq_i²`; `E C_i`; `z_i=1−E C_i`;
  `R_J=Σ_i−ln(E C_i)−2Λln(1/s)`; `B2=Σ_i[z_i+z_i²/2]−2Λln(1/s)≤R_J`;
  `target=2Λln(1/s)=E[a]ln(1/s)`. Tensor additive.
- Known n2 u1 values (to verify):
  - **p2** (support21): `R_J=.2346965315`, `B2=.226114669`, `R2=.311468746`,
    `EC=[.739722,.850667]`, `Var=[.042144,.036924]`, Cov −.011758.
  - **p1²** (support25): `R_J=.40999981`, `R2=.52792605`, `R_phi=.65591386`;
    `B2` expected `2*.19452844=.38905688` (verify; p1 B2 `.194528442`).
  - **uniform n2**: `R_J=1.40719882`, `R2=1.40719882`, `EC=.362994` constant;
    `B2=2*.530125?=1.060249?` (verify uniform n1 B2 .530125; n3 1.590374).
  - H n3 is global tested min `.08125121` but NOT in n2; S20 s=.6 n2 has
    `R_J=.19338871`, `B2=.189770421` (s=.6 window; not u1 P2).
- Phase-18 n2 optimization: p2 min R_J `.2346965315`; 60 random LP vertices
  min `.29334439`; 80 mixtures min `.60897384`; u1 SLSQP p2. Phase-22 B2 n2
  not exhaustively minimized over P2.
- **Goal:** certify `min_{P2} R_J` or `B2` >0 (ideally exact min at p2 and
  value `.2346965315` / `.226114669`), or find a P2 point below p2/negative.
  n2 dim24 may allow exact algebra/SOS/interval B&B; tangent/SOS for Q
  already attempted globally (Phase21 numerical infeasibility not certified).
- H boundary deterministic-row obstruction at n3 does not occur identically
  in P2; understand whether n2 positivity is easier and whether it lifts.

## Phase-23 tasks

1. **w1:** exact/high-precision evaluator for R_J,B2,R2 on P2; verify p2,
   p1², uniform, S20 values; enumerate P2 vertices/LP vertices/extreme
   supports; compute R_J/B2 at vertices; look for vertex below p2 or negative;
   exact algebraic p2 values in Q(u1) and certified membership/KKT.
2. **w2:** direct optimization/search of R_J and B2 over P2 (dim24):
   random LP vertices/convex mixtures, deformed/H-like directions, SLSQP/
   Powell/multistart/coordinate, interval B&B if feasible; seek below-p2 or
   negative; report coverage/minima/slopes.
3. **w3:** analytic/SOS structural attempt: characterize P2 vertices/faces,
   convexity/concavity along simplex, reduce min to vertices/boundary, try
   exact proof R_J≥R_J(p2) or B2≥B2(p2); check SOS polynomial/tangent
   certificate possibilities; identify obstruction if no proof.
4. **w4:** polynomial/SOS/interval certificate attempt specifically on P2:
   B2 quadratic-in-z plus rational E C_i; tangent lower bounds, explicit
   denominators, exact rational arithmetic or certified interval B&B; report
   rigorous lower bound or certified counterexample; no overclaim.
5. **w5:** PTC audit: independent exact evaluator/P2 membership/KKT; verify
   known values, vertex list, optimization/certificate claims; deterministic
   PASS/FAIL.

## Deliverables

Root: `PHASE23_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
