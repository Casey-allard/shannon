# c7-e-w3 — Phase 41: P6 polytope/vertex theory; rank, support bound, known crystals, random-objective sampling caveats

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-191`) |
| Phase-41 target | theory P6 polytope/vertices: equality rank `5^6=15625`, vars `7^6=117649`; basic feasible support≤rank; known crystals relation to vertices; random-objective vertex sampling distribution; R2/Rphi behavior; no overclaim |
| Status | `partial` — polytope theory completed. `P6={p∈R^{117649}: W^{⊗6}p=θ^{-6}1,p≥0}`; single `W1` eigenvalues zero at `k=3,4`, rank5; `A=W^{⊗6}` shape `15625×117649`, full row rank `15625`; `Σp=1` implied by multiplying by `1^T` (`1^TW=(7/θ)^6 1^T`); affine dimension `102024`. Every **basic feasible vertex has support≤15625**. Known uniform hitting-plane n6 crystals have support `7^4=2401` (much smaller; `2401/15625` not the bound) and are feasible; vertex status requires column independence `W_S` full rank and is checked by w1/w2 LP. H-periodic q with full quotient support `343·2401=823543>15625` cannot be a vertex. Random-objective LP samples a vertex via normal cones, **not uniformly** over vertices; no closed-form R2/Rphi distribution; generic high-support vertices likely higher R2/Rphi (Phase39 general G high values) but no theorem; nonlinear R2/Rphi need not be minimized at LP vertices. No LP solve/evaluation in this theory member. **Correction:** lead baseline `.030747107975/.296847404346` pairs K* R2 with n6 Rphi-min from another orbit; K* has `Rphi=.328194578`; n6 R2-min orbit has `Rphi=.327422050`. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. P6 linear-algebra structure (`scripts/01_P6_theory.py` → `outputs/01_P6_theory.json`)

`W=W_{u1}` 7×7 with diag1, adjacency u1; real eigenvalues
`[2.109916264,1.692021472,0.753020396,~1.1e−16,0,0.753020396,1.692021472]`; zero at `k=3,4`, **rank5**. `W^{⊗6}` rank `5^6=**15625**`.

- Variables `7^6=117,649`; equality matrix `A=W^{⊗6}` has shape **15625×117649**, full row rank15625; consistent RHS `θ^{-6}1` (uniform p feasible); `P6={Ap=θ^{-6}1,p≥0}`.
- `Σp=1` is **implied**, not an extra independent row: `1^T W=(7/θ)^6 1^T`, so `1^T A p=(7/θ)^6 Σp=θ^{-6}·7^6=(7/θ)^6` ⇒ `Σp=1`.
- Affine dimension = variables − rank = `117649−15625=**102024**`.

**Vertex support bound:** a basic feasible solution of `{Ap=b,p≥0}` has at most rank(A)=**15625** positive variables (nondegenerate exactly15625; degenerate less). No LP vertex can have support>15625. This is only a necessary sparsity bound; not every p with support≤15625 is a vertex (columns `A_S` must be linearly independent / extreme).

---

## 2. Known crystals vs vertices

- Uniform `p` on `H=K^⊥` for any n6 hitting plane `K` (dim2) has support `|H|=7^{6−2}=**2401**`, far below15625. Feasible in P6 (forcing matrix) and sparse; **whether it is an LP vertex requires the columns `W^{⊗6}_{:,x}` for `x∈H` to be linearly independent** (full column rank2401). This is not automatic from support<rank; w1/w2 should verify by rank/reduced system/high-precision LP. If independent, the uniform crystal is a degenerate? No, support2401<15625 so basic degenerate vertex (15625−2401 zero basic variables).
- H-periodic `p_q(x)=q(Kx)/|H|` with support `2401·(#nonzero cosets in supp q)`; full quotient q support823543>15625 ⇒ cannot be a vertex (support>rank). Sparse q with support≤6 cosets could have support≤14406≤15625 and might be a vertex if independent.
- Known n6 values: K* `R2=.030747107975,Rphi=.328194578,RJ=−.020398119960,D=11,support2401`; lead K `R2=.190253473026,Rphi=.328820050559,RJ=.105648766899,D=13,support2401`; n6 R2-min orbit `R2=.021955432225,Rphi=.327422050195`; n6 Rphi-min orbit `.296847404346`. **Lead baseline `.030747107975/.296847404346` mixes K* R2 with a different orbit's Rphi-min; use `.328194578` for K* and `.296847404` only for the other orbit.**
- Number of vertices unknown/huge; no simple vertex count; many possible supports≤15625. Known crystals are a tiny special algebraic subset (hitting-plane uniform densities), not typical random vertices.

---

## 3. Random-objective LP vertex sampling: geometry/caveats

- Maximizing a random objective `c·p` selects an optimal vertex according to its **normal cone** (solid angle/cone volume), not uniformly over vertices; Gaussian random `c` gives probability proportional to Gaussian measure of normal cone. Vertices with large cones/near generic directions dominate samples; solver degeneracy/tie-breaking also biases; no closed-form distribution of support or R2/Rphi at sampled vertices.
- Generic random objectives likely lead to high-support vertices (up to15625) with no shared line/block structure; Phase39 general non-block systematic K had `R2=1.0823,Rphi=1.5946` vs sparse crystal minima `.021955/.296847`; so random LP vertices are plausibly higher, but **no theorem** says R2/Rphi increase with support or that vertices cannot be lower; nonlinear objectives need not attain minima at polytope vertices (nonconcave R2/Rphi; convex mixtures/interior points could in principle be lower, though tested mixtures raised values). Random sampling is heuristic coverage, not a proof of n6 minima or of all-n positivity.
- Objective design: sparse/structured objectives can target known crystals; directed objectives away from faces/crystals explore other vertices. Each HiGHS solve over15625 equalities×117649 vars is substantial; w1/w2/w4 report exact vertex support/feasibility/R2/Rphi. No LP runs in this theory member; no new values/negative; no overclaim.

---

## 4. Artifacts

Under `runs/phase41/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_P6_theory.py` → `outputs/01_P6_theory.json`, `outputs/01_run.log` | P6 rank/dimension/support-bound theory, W eigenvalues, known crystal supports/values correction, random-objective/vertex caveats |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: Phase27/35/39/40 results/synthesis, phase41 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| P6 vars117649, A=W^⊗6 rank15625, affine dim102024; Σp=1 implied; BFS support≤15625 | exact linear algebra | §1; `01_P6_theory.json` |
| Known n6 crystals support2401<15625 feasible; vertex status needs column independence; full-support H-periodic q support823543 not vertex | theory/open verification w1/w2 | §2 |
| Baseline pairing correction: K* Rphi .328194578; n6 Rphi-min .296847404 other orbit; n6 R2-min orbit Rphi .327422050 | correction | §2 |
| Random-objective LP samples normal-cone-biased vertices not uniform; no R2/Rphi distribution theorem; generic likely high; nonlinear minima not necessarily vertices; no LP in this theory member | theory/caveats | §3 |
| Random LP vertex minima/counterexample; all-n proof | **OPEN**, w1/w2/w4 | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
