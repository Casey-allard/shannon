# c7-e-w3 — Phase 42: P4/P5 polytope/vertex theory, known product vertices, random-objective sampling caveats

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-194`) |
| Phase-42 target | theory P4/P5 vertices/support≤625/3125; known crystals/feasibility/vertex status; random-objective normal-cone sampling; possible R2/Rphi drop; no overclaim |
| Status | `partial` — P4/P5 polytope theory completed. `A=R^{⊗n}`, `R=W1[:5,:]` rank5; P4 shape625×2401 rank625, affine dim1776, nnz15^4=50,625; P5 shape3125×16807 rank3125, affine dim13682, nnz15^5=759,375; BFS vertices support≤625/3125. Verified p1 support5 principal `W1[S,S]` eigenvalues `[.102059,1.897941]` (min>0, det .170915)>`p1` is a nondegenerate P1 vertex; tensor powers give **p1^4 support625 nondegenerate P4 vertex** and **p1^5 support3125 nondegenerate P5 vertex**. H n3 support49 etc are sparse feasible points (vertex status needs column independence). Random-objective LP samples normal-cone-biased vertices, not uniform; generic high-support vertices likely higher R2/Rphi, but no monotonicity/min-at-vertex theorem; nonlinear R2/Rphi may not be minimized at vertices. No LP solves/evaluations in this theory member; w1/w2/w4. No overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. P4/P5 structure (`scripts/01_P4P5_theory.py` → `outputs/01_P4P5_theory.json`)

`W1=W_{u1}` eigenvalues `[~0,~0,.753020,.753020,1.692021,1.692021,2.109916]`, zero at k=3,4, **rank5**. `R=W1[:5,:]` 5×7 rank5; `A_n=R^{⊗n}` shape `5^n×7^n`, full row rank `5^n`, RHS `θ^{-n}1`; `Σp=1` implied (`1^TW=(7/θ)^n 1^T`).

| polytope | vars | rank(A) | affine dim | A shape | A nnz=15^n | BFS support≤ |
|---|---:|---:|---:|---|---:|---:|
| P4 | 2401 |625|1776|625×2401|50,625|625|
| P5 |16807|3125|13682|3125×16807|759,375|3125|
| (P6) |117649|15625|102024|15625×117649|11,390,625|15625|

Support bound is necessary, not sufficient; active columns must be linearly independent for a vertex. Known uniform hitting-plane crystals supports `7^{n−r}` are much smaller (e.g. n6 2401, n3 line H 49); they are feasible in P_n and may be degenerate vertices if relevant column submatrix has full column rank.

---

## 2. Known product crystals and verified vertex status

`p1` n1 weights `[a,b,b,a,0,c,0]` on support `S={0,1,2,3,5}`; `W1[S,S]` eigenvalues `[.10205888,1.89794112]` (both >0, det `.17091519`) ⇒ columns `W1[:,S]` independent ⇒ `p1` is a nondegenerate P1 vertex (support5=rank5). Since `(W1^{⊗n})` restricted to `S^n` equals `W1[S,S]^{⊗n}` (Kronecker principal minor) and eigenvalues multiply positives, `A` restricted to `S^n` has full column rank `5^n` while support `|S|^n=5^n`; hence **p1^4 is a nondegenerate P4 vertex (support625) and p1^5 is a nondegenerate P5 vertex (support3125)**.

Known values: p1 n1 `R2=.2049999034,RJ=.2049999034,Rfull=.2049999034`; tensor additivity ⇒ p1^4 `R2=RJ=Rfull=.81999961`, p1^5 `1.02499952`; H n3 `R2=.0812512111,Rphi=.15249066,support49`; H×p1 support245 etc. p1 tensor powers are high-R2 vertices, not near n9 minima; other sparse crystals (H-like line products, n2p2 etc) should be checked by w1/w2. Full-support H-periodic q can exceed BFS support bound (not vertex); sparse coset q may be vertex if independent.

---

## 3. Random-objective LP sampling caveats

- Maximizing random `c·p` returns a normal-cone-selected vertex (Gaussian measure on normal cones), **not uniform** over vertices; large normal cones/generic directions dominate; solver degeneracy/tie-breaking biases sample; no closed-form distribution of support/R2/Rphi.
- Generic random vertices likely have high support (up to625/3125) without shared line/block product structure; Phase39 general non-block n21 G had R2=1.0823/Rphi=1.5946 vs sparse crystal values; so random vertices plausibly higher but no monotonicity theorem. Nonlinear R2/Rphi need not be minimized at polytope vertices; interior/mixtures could in principle be lower (tested mixtures raised).
- P4/P5 are small enough (nnz50625/759375) that w1/w2/w4 can sample many HiGHS vertices; each vertex p feasible (`Ap=b`, p≥0,sum1 implied), support≤625/3125, then evaluate n4/n5 R2/Rphi using prior D-trie/evaluators. No LP runs/evaluations in this theory member; no new values/negative; no proof random vertices cannot drop or be lower; no overclaim.
- No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase42/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_P4P5_theory.py` → `outputs/01_P4P5_theory.json`, `outputs/01_run.log` | W1 rank/eigen, P4/P5/P6 dims/nnz/support bounds, p1 support Wsub eigen/det and tensor vertex proof, known crystal values, random-objective/theory notes |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase27/35/39/41 results/synthesis, phase42 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| P4 vars2401/rank625/dim1776/nnz50625; P5 vars16807/rank3125/dim13682/nnz759375; BFS support≤625/3125 | exact linear algebra | §1; JSON |
| `W1[S,S]` eigen min.102059>0,det.170915 ⇒ p1 nondegenerate P1 vertex; p1^4/p1^5 nondegenerate P4/P5 vertices support625/3125; H-like sparse points feasible, vertex needs check | proof+exact numeric | §2; JSON |
| Random-objective vertices normal-cone biased not uniform; no distribution/min-at-vertex theorem; generic high-support likely high R2/Rphi; nonlinear objective may not be minimized at vertices; no LP runs here | theory/caveats | §3 |
| Random P4/P5 vertex minima/counterexample; all-n proof | **OPEN**, w1/w2/w4 | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
