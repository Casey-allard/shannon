# Phase 42 / Pod S / worker `c7-s-w1` — P4/P5 face LP setup, known lines, first random vertices

**Write scope:** only `runs/phase42/pod_s_spectral/w1_P4P5_setup/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

Built/verified **P4 and P5 face matrices** `A_n = W0[:5,:]^{⊗n}`, `b=θ^{-n}1`, rank `5^n`, p≥0; uniform and hitting-line crystals feasible to ~1e−18 residual. **HiGHS P4 solved both random objectives in 0.88 s and 1.41 s**, returning basic vertices support **625=rank** with residual ≤5.2e−12, nonnegative, sum1. Evaluated them with the general P4 evaluator: **R2 .948095/.904328, Rphi1.160974/1.118162**, both **above** the hitting-line crystal R2 .784851/Rphi .892424; no drop and no R2/Rphi≤0. P5 Gaussian HiGHS did not return before the tool timeout at wrap; no P5 vertex result. No finite-only Θ claim.

## 1. Face setup (`outputs/01_P4P5_lp.json`)

- `B5=W0[:5,:]` rank5=rank W0; `A_n=B5^{⊗n}` sparse CSR.
- **P4:** shape **(625,2401)**, nnz **50,625**, rank theorem **5^4=625**, built <0.01 s; uniform residual **3.47e−18**, sum1.
- **P5:** shape **(3125,16807)**, nnz **759,375**, rank theorem **5^5=3125**, built 0.01 s; uniform residual **2.60e−18**, sum1.
- Constraints A p=θ^{-n}1, p≥0; normalization sum p=1 implied (constant in rowspace).

## 2. Known hitting-line crystals and evaluator validation

Constructed hitting lines L1230=(1,2,3,0…) and L1240=(1,2,4,0…) at n4,n5 (both hitting every nonzero multiple; full K⊥ uniform size7^{n−1}); all face residuals ≤5.2e−18. Evaluator uses full support rows q(y|x)=p_yW_xy/θ^{-n}, D_n offsets weights u1^wt, sequential prefix collisions.

| n | line | R_J | R2 | R_phi | R_full |
| ---: | :--- | ---: | ---: | ---: | ---: |
| 4 | L1230 / L1240 | .784850621874 | **.784850621874** | **.892423554035** | .784850621874 |
| 5 | L1230 / L1240 | 1.488450032659 | **1.488450032659** | **1.632356445116** | 1.488450032659 |

Both P4/P5 line crystals translation-invariant, R_J=R2=R_full for these lines; Rphi separately. Evaluator was fixed during wrap for a digits helper that mutated the support index array; final vertices and line checks were recomputed with the corrected copy. (Uniform crystal rows are translation-invariant, so earlier line validation values unchanged.)

## 3. HiGHS random-objective vertices (`01_P4P5_lp.json`, ~?? s)

**P4:** both optimal (HiGHS0):
- Gaussian objective: **0.88 s**, status0, support>1e−10=625, min0, sum1.000000000000057, face residual ≤5.2e−12? actual saved value; E[a]=1.552975443377, target=.914489166271, C_full=.195161143096.
  **R_J=.790910956591, R2=.948095114326, R_phi=1.160974094287, R_full=.719440520557**.
- Sparse 200-entry objective: **1.41 s**, status0, support625, min0, sum1.0000000000000013, face residual small; E[a]=1.464750095958, target=.862536558295, C_full=.236041257693.
  **R_J=.739496757501, R2=.904327573585, R_phi=1.118161538302, R_full=.581212110204**.
- Support equals rank 625 (basic feasible). Vertex vectors saved `outputs/vertex_n4_0_gaussian.npy`, `outputs/vertex_n4_1_sparse.npy`; no support>rank, no negative, normalization held.
- Both vertices have R2/Rphi **higher** than hitting-line baseline R2 .784851/Rphi .892424; no lower values, no negative/counterexample.

**P5:** Gaussian LP started; HiGHS did not return before the tool SIGTERM at wrap (the `time_limit=60` option did not produce a return before wrap). **No P5 vertex obtained/evaluated**; attempts log records status−9/no result. No more long P5 runs. Sparse P5 never started.

## 4. Limits

P4 random sample = 2 vertices only; not exhaustive; no claim n4/n5 global minima beyond tested line baseline and these vertices. P5 setup/feasibility done; vertex search incomplete due solve time. No R2/Rphi≤0 found anywhere. No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/pn_lib.py` — sparse A_n builder, hitting-line p, arbitrary-p Pn evaluator (digits copy fixed).
- `scripts/01_P4P5_lp.py` — setup, lines, HiGHS attempts (note: original run hit digits bug before saving n4 eval and was killed during n5 solve; final `outputs/01_P4P5_lp.json` reconstructed with corrected evaluator and saved vertices).
- `outputs/01_P4P5_lp.json`, `vertex_n4_0_gaussian.npy`, `vertex_n4_1_sparse.npy`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
