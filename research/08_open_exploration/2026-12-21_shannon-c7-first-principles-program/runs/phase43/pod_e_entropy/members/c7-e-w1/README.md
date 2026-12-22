# c7-e-w1 — Phase 43: P5 setup/known feasibility verified; highspy warm-start LP timed out (no vertex)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 43 (`task-197`) |
| Target | P5 setup; highspy availability/warm start; construct feasible line and H×p2 P5 crystals; verify A=W1[:5,:]^{⊗5}, b=θ^-5; random-objective solves/vertices; evaluate n5 R2/Rphi; seek below targets/≤0 |
| Status | **Partial/honest timeout: P5 matrix and two known feasible P5 crystals verified; no LP vertex obtained.** `A=W1[:5,:]^{⊗5}` shape `(3125,16807)`, nnz `759,375`, b=θ^-5; line crystal and H×p2 feasible residual ≤`2.6e−18`. `highspy 1.16.1` available; sparse warm start from known line crystal accepted, but dual/simplex run hit `time_limit=30 s` with **infeasible partial solution** (`minp=−1.057`, sum1.382, residual `.0429`, status time-limit), not a vertex. scipy `highs-ipm` hit20s limit with feasible primal but no optimality/vertex. **No P5 random-objective vertex, no n5 R2/Rphi at LP vertices.** No below-target/≤0; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase42.md](README_phase42.md), [README_phase41.md](README_phase41.md).
Natural logs. `W1=tensor_W(u1,1)`, `R=W1[:5,:]`, `A=R^{⊗5}`;
`b=θ^{-5}・1=.002487917066900068`; `N=7^5=16807`, `M=5^5=3125`.

---

## 0. Outcome in one screen

1. **P5 matrix verified:** `R=W1[:5,:]` rank5; `A=R^{⊗5}` shape
   **3125×16807**, **nnz=759,375** (3^5=243 per row, CSR ~9MB);
   `b=θ^{-5}1=.002487917066900068`; rank `5^5=3125` by tensor
   independence; uniform/known face points satisfy; sum p=1 implied.
2. **Known feasible P5 crystals constructed and verified:**
   - **Line crystal** `K=span(1,2,3,0,0)` in F7^5; `H=K⊥` support
     **2401=7^4**; uniform p: sum1, `A p=b` residual
     `2.60e−18`. Prior values `R2=1.488450033,Rphi=1.632356445`.
   - **H×p2 product** (H n3 × p2 n2): support **1029=49×21**; sum1,
     residual `1.73e−18`. Prior exact values
     `R2=.392719957156917,Rphi=.584176013899461,R_J=.334809372960831`
     (matched rep_scaling).
3. **Solvers tested:**
   - `import highspy` **YES**, version `1.16.1`.
   - Built HighsLp directly (3125 rows,16807 cols, CSR A, bounds p≥0),
     random Gaussian objective seed4301, `time_limit=30`, `presolve on`,
     and called `setSolution` with the sparse line crystal (2401 nonzeros).
     `setSolution` returned kOk, but `run()` returned **kWarning /
     modelStatus kTimeLimit** after `33.22 s`. Its returned solution is a
     partial infeasible iterate (`supp1067,minp=−1.057065,sum1.382049,
     A residual .042907`), **not a vertex and not evaluable as a P5 face
     point**.
   - `scipy.optimize.linprog(method='highs-ipm',time_limit=20,presolve=True)`
     returned status1/time-limit after `20.32 s` with primal feasible status
     but no optimality/vertex; no column values used.
   - No random-objective P5 vertex was returned by either route.
4. **n5 R2/Rphi at LP vertices:** none computed. We did not construct a n5
   arbitrary-p evaluator in the available time because there were no feasible
   vertex candidates; known line/Hxp2 values above are prior verified
   crystal/product values. No vertex compared to `.392719957/.584176014`,
   no below-target, no R2/Rphi≤0 evidence.
5. **w4/w5:** other workers also report highs-ipm/highs-ds time limits and no
   vertex; no P5 vertex values exist in this phase. No proof; no
   unconditional Theta claim; EOH out of scope.

---

## 1. Exact setup / artifacts

- `A=R^{⊗5}` built by four `scipy.sparse.kron` products of R (5×7);
  shape/nnz printed above.
- Known line p built by filtering all `7^5=16807` states with
  `x0+2x1+3x2=0 mod7`; Hxp2 built as `kron(p_Hn3,p2_exact)` using
  Phase23 exact p2 weights (support21) and H n3 uniform hyperplane support49.
- Artifacts: `outputs/p5_lp.json` (matrix facts, known feasibility/prior
  values, highspy/scipy status/timing/partial solution metrics),
  `scripts/phi_collision.py`, `scripts/entropy_lib.py` copied.
  No pycache/network/installs/git; writes only this member directory.

**Failed/incomplete:** P5 LP vertex sampling (highspy warm start30s timeout,
scipy IPM20s timeout), random objectives beyond seed4301, n5 evaluator at
vertices, P5 R2/Rphi search. No claim about feasibility/infeasibility or
global P5 minima.

---

## 2. Handoff to lead

- P5 A=W1[:5,:]^{⊗5} shape3125×16807,nnz759,375,b=θ^-5 verified.
- Known line crystal support2401 residual2.6e−18 (prior R2 1.488450033,Rphi
  1.632356445); H×p2 support1029 residual1.73e−18 (prior R2
  .392719957156917,Rphi .584176013899461).
- highspy1.16.1 available; warm start accepted; highspy run hit30s time limit
  with infeasible partial point (not vertex). scipy highs-ipm20s time-limit
  feasible primal no vertex. No random-objective P5 vertex or n5 LP-level
  R2/Rphi; no below-target/≤0; no proof; no unconditional Theta claim.
