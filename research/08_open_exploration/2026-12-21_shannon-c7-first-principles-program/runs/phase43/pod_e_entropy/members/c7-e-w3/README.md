# c7-e-w3 — Phase 43: P5 LP theory; warm start/basis vs IPM interior; known P5 vertices/products and possible lowering

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-197`) |
| Phase-43 target | theory P5 vars16807/rank3125/dim13682/support≤3125; known line/product minima; warm-start LP/basic solution behavior; IPM interior vs vertex/crossover; product minima vs generic vertices; possible lowering; no overclaim |
| Status | `partial` — P5 polytope/warm-start/sampling theory completed. `P5`: vars16807, rank3125, affine dim13682, `A=R^{⊗5}` nnz759375, BFS support≤3125. Known product `H n3×p2 n2` support `49·21=**1029**`, `R2=.3927199571`, `Rphi=.584176014`, `RJ=.3159477421`, `Rfull=.3421658911` feasible; `p1^5` nondegenerate vertex support3125, `R2=1.31981513`, `Rphi=1.63978466`; line n5 crystal support2401, `R2=1.488450033`, `Rphi=1.632356445`. Warm-start `setSolution` does not force optimum/basic vertex; simplex may pivot away; IPM returns dense interior point (support≫3125, not vertex) unless crossover (verify support≤3125/basis); random-objective vertices normal-cone biased, generic high-support likely high R2/Rphi; nonlinear R2/Rphi not guaranteed min at vertices. No LP solves/evaluations in this theory member (w1/w2/w4); possible lowering open; no overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. P5 structure and known feasible minima (`scripts/01_P5_theory.py` → `outputs/01_P5_theory.json`)

`P5={p≥0: W1^{⊗5}p=θ^{-5}1}`, `W1` rank5; `R=W1[:5,:]`; `A=R^{⊗5}` shape **3125×16807**, full row rank3125, `nnz=15^5=**759,375**`; affine dim `16807−3125=**13682**`; `Σp=1` implied. BFS vertices support≤3125.

Known P5 values:
- **Product `H n3×p2 n2`:** support `49×21=1029<3125`, feasible (product of face points is face); tensor additive:
  `R2=.0812512111+.311468746=.3927199571`, `Rphi=.15249066+.4316853509=.584176014`, `RJ=.0812512111+.234696531=.315947742`, `Rfull=.0812512111+.26091468=.342165891`. This is the current best known P5 product minimum target `.392719957/.584176014`; support1029 is sparse, vertex status (column independence) needs w1/w2 verification (could be degenerate vertex).
- **p1^5:** nondegenerate vertex support3125 (Phase42 p1 principal minor proof), `R2=5×.263963026=**1.31981513**`, `Rphi=5×.327956932=1.63978466`, `RJ=Rfull=5×.204999903=1.024999515`; high, not near product min.
- **Line n5 crystal:** support `7^4=2401`, `R2=1.488450033`, `Rphi=1.632356445`; sparse feasible, possibly degenerate vertex.
- Other n5 products/crystals (H×p1² support1225, p2×H etc) may be relevant; w1/w2 evaluate.

---

## 2. Warm-start LP / basic solutions vs IPM interior

- `Highs.setSolution(p0)` supplies a starting primal/dual solution near known feasible crystal; it does **not** make `p0` optimal for a random objective or force the final basis. Simplex/IPM still follows objective; if `p0` is not optimal it will pivot away (possibly useful warm start near a crystal face and faster convergence). A warm **basis** (`setBasis`) is stronger than a solution vector but availability/build-dependent; if basis corresponds to crystal support, degenerate pivots may keep support sparse.
- **IPM** returns an interior (analytic-center-like) point of P5: typically all/many of16807 variables positive, support≫3125; such a point is **not an LP vertex** and cannot be claimed as a basic feasible vertex. It is still a feasible P5 face point and can be evaluated for R2/Rphi, but its support exceeds the BFS bound, so vertex/min claims require **crossover** (HiGHS default or explicit run_crossover) or dual simplex. After any solver result verify `Ap=b` residual, `p≥0`, support≤3125, basis/vertex status, status optimal; report IPM interior separately from basic vertices.
- `highs-ipm` may run crossover by default; whether returned solution is basic depends options/solver status. `highs-ds`/presolve returns basic optimal vertices directly but may be slow (Phase42 timeouts25–180s are solver-time, not infeasibility). `time_limit` partial solutions/IPM interior must not be claimed optimal or vertices.
- Warm-starting from product `H×p2` support1029 can explore vertices adjacent to it; objective alignment could keep/improve support structure; random objective may leave. No guarantee lower nonlinear R2/Rphi.

---

## 3. Random-objective vertices vs product minima; possible lowering

- Random `c·p` LP selects vertex by normal-cone Gaussian measure, not uniform; generic objectives favor large normal cones/high support (up to3125) without shared line/block product algebra. P4 random HiGHS vertices all had support623–625 and R2 `.904–1.042`, Rphi `1.118–1.225`, worse than known n4 crystals (product H×p1 `.345/.480`, line `.785/.892`). Analogously P5 random vertices likely have high R2/Rphi vs product `.3927/.5842`; no theorem (support/geometry correlations can vary).
- Nonlinear R2/Rphi need not be minimized at polytope vertices; interior/mixtures could in principle lower (tested n9 mixtures raised). Random vertex sampling heuristic; P5 has no obtained random vertex in Phase42; w1/w2/w4 retry with highspy/warm start/IPM crossover. No new LP runs/evaluations in this theory member; no new values/negative; possible lowering open; no obstruction proof; no overclaim.
- No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase43/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_P5_theory.py` → `outputs/01_P5_theory.json`, `outputs/01_run.log` | P5 dims/nnz/support, product/H×p2, p1^5, line values/supports, warm-start/IPM/crossover and sampling/lowering theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase42 synthesis/README, phase27/35/39 results, phase43 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| P5 vars16807, rank3125, dim13682, nnz759375, BFS support≤3125 | exact linear algebra | §1; JSON |
| H×p2 product support1029 feasible R2=.3927199571,Rphi=.584176014,RJ=.315947742,Rfull=.342165891; p1^5 nondegenerate vertex R2=1.31981513,Rphi1.63978466; line R2=1.488450033,Rphi1.632356445 | tensor additivity + Phase42 vertex proof | §1; JSON |
| Warm-start setSolution not force optimum/basis; IPM interior support≫3125 not vertex; crossover/dual simplex verify support≤3125/basis; time_limit partial not vertex | theory/caveats | §2 |
| Random-objective normal-cone biased; generic high support likely high R2/Rphi; nonlinear R2/Rphi not guaranteed min at vertices; P5 random vertices not yet obtained; possible lowering open | theory/open | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
