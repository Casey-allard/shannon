# Phase 41 / Pod S / worker `c7-s-w1` — full P6 face LP setup, validation, first HiGHS attempts

**Write scope:** only `runs/phase41/pod_s_spectral/w1_LP_setup/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Located/reconstructed and verified the full P6 face LP matrix:
`A = B5^{⊗6}` (15625×117649, **11,390,625 nnz**, rank **15625**), with `B5=W0[:5,:]` (rank5=rank W0), constraints **A p = m·1**, m=θ⁻⁶, p≥0. Uniform and four known n6 crystals satisfy residual `<8e−19`; sum p=1 is implied (constant vector lies in rowspace). Built A in **0.36–0.69 s**. Validated a general arbitrary-p∈P6 evaluator on known crystals (including corrected n6 Rphi-min orbit1). **HiGHS full LP did not return a vertex under 90 s time limits** for Gaussian or sparse random objective (status `1: Time limit reached`; primal_status Infeasible under timeout is not a proof of infeasibility). No random-objective vertex values or R2/Rphi search results; explicit solve-time obstruction reported. No finite-only Θ claim.

## 1. Exact face matrix construction/verification (`outputs/01_face_setup.json`)

- W0=7×7 local matrix `I+u1A(C7)`, ranks 5; selected independent rows `B5=W0[:5,:]` (5×7 rank5).
- `A = B5 ⊗ B5 ⊗ ...` six times, scipy sparse CSR: **shape (15625,117649), nnz 11,390,625**, dtype float64. Rank =5⁶=15625 exactly by rank multiplicativity for Kronecker products; rows independent; no dependent constraints dropped.
- b = m·ones, m=θ⁻⁶; uniform p0=1/117649: max|A p0−b|=**6.29e−18**, Σp0=1. Constant vector in rowspace of B5/W0 ⇒ Σp=1 implied by Ap=b.
- Matrix not stored as a large binary; deterministic builder `scripts/face_lib.py` rebuilds in <1 s.

## 2. Known crystal feasibility and evaluator validation (`01_face_setup.json`, ~14 s)

All p uniform on full K⊥ (size2401=7⁴), not just D offsets; face residual **7.59e−19** for all:

| crystal | D | R_J | R2 | R_phi | R_full | EC |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| K* original rows [[0,2,3,1,1,0],[1,5,3,2,0,2]] | 11 | −.020398119960 | .030747107975 | .328194578473 | .048171111079 | [.734697,.737685,.958264,.692843,1,1] |
| n6 R2-min orbit rows v1=[0,1,0,1,2,3],v2=[1,2,2,0,5,3] | 11 | −.011568915343 | **.021955432225** | .327422050195 | .048171111079 | [.734697,.633056,.81448,.94153,1,1] |
| lead K rows [[1,1,2,4,6,4],[5,3,2,1,5,6]] | 13 | .105648766899 | .190253473026 | .328820050559 | −.065347000819 | [.494144,.826585,.728297,.924795,1,1] |
| n6 Rphi-min **orbit1** ordered rows_order [[0,3],[0,1],[0,2],[1,0],[2,0],[3,1]] (v1=[0,0,0,1,2,3],v2=[3,1,2,0,0,1]) | 11 | .145891019450 | .171954789950 | **.296847404341** | .048171111079 | [.556706,.591847,.924795,1,1,1] |

Validation matches prior values: K* .030747107975/.328194578473; R2-min .021955432225/.327422050195; lead .190253473026/.328820050559; Rphi-min .296847404341 is **orbit1** (not K*), with ordered rows above. Evaluator computes row q(y|x)=p_y W_xy/m, sequential collisions over support, E_a/target, C_full/Rfull, and uses full K⊥ support; max row sums≈1.

## 3. HiGHS full-LP attempts (`outputs/02_lp_vertices.json`, ~191 s)

Built A,b; random objectives: (0) dense Gaussian, (1) sparse (1000 nonzero random entries). `linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':90,'presolve':True})`:
- Gaussian: status **1** (`Time limit reached. HiGHS Status 13: model_status Time limit reached; primal_status Infeasible`), 97.93 s.
- Sparse: status **1** same timeout message, 93.04 s.
- No feasible solution vector returned; no support size/vertex/objective or R2/Rphi evaluation saved. The timeout primal_status is **not** an infeasibility certificate; LP is feasible because known crystals are explicit feasible points.
- Obstruction: full face LP with 15625 dense-ish equality rows / 11.39M nonzeros /117649 nonnegative vars did not yield a basis in 90 s after presolve; no reduced formulation attempted/claimed. No more long LP runs per lead wrap.

## 4. Limits

Known-crystal feasibility and evaluator validated; **no random-objective vertex sampled**, so no below-min or counterexample search result at n6 from LP. No finite-only `Theta(C7)` claim; corridor unchanged. No arbitrary caps asserted as mathematical impossibility—only recorded 90 s timeout.

## Files/reproduce

- `scripts/face_lib.py` — sparse A builder, known basis/crystals, arbitrary-p P6 evaluator.
- `scripts/01_face_setup.py` — setup+validation (~14 s; log `outputs/01_face_setup.log`).
- `scripts/02_lp_vertices.py` — two 90 s HiGHS attempts (~191 s).
- `outputs/01_face_setup.json`, `02_lp_vertices.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
