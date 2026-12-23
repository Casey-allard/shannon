# Chunk 25 — Synthesis (`Alpha-Constrained-Q-Floor-With-Positivity` + `Beta-Clique-Space-Spectral-Duals-And-Atlas` + `Gamma-Verifier`)

- **Date:** 2026-12-23
- **Gamma-Verifier Verdict:** `OVERALL: PASS | failed=[]` (`36.211 s`, zero shared code, single-threaded, SHA-256 `c62a442d4ddba747e5b908d9bee7f24001ea7ca4c45f82396160a215d2c1c1af`)
- **Host Safety:** Strictly sequential, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, zero multiprocessing, `< 35 MB` RAM peak.

## 1. Verified Findings

### Alpha (`alpha_constrained_Q_floor_with_positivity` — `15.346 s`, SHA-256 `5bbb4f5f1a070f99b1cca51eee556797b87e1750dd50ebcb307acd2034d4cf66`)
- **Independent Check:** Reconstructed `g` from `best_z`, verified `Q_d`, `Phi_box`, `Phi_both`, and direct spatial `np.roll` `2^d`-clique feasibility across `C_5^2, C_7^2, C_7^3` and all trade-off endpoints.
- **PROMINENT SIGNAL — Box Positivity `x in [0, 1]^n` Alone Shatters `Q_d = 0` on `C_7`:**
  Directly answering Chunk 24 Part C's question (`inf Q_2 = inf Q_3 = 0` unconstrained on `B_{>=1}`):
  - **`max Phi_box` on `Q_d = 0` (`x = c + g in [0, 1]^n`, ZERO clique constraints!):**
    - `C_5^2`: **`1.000000`**
    - `C_7^2`: **`0.350171`** (`65%` below Booleanity!)
    - `C_7^3`: **`0.229132`** (`77%` below Booleanity, shrinking from `d=2` to `d=3`!)
  - **`max Phi_both` on `Q_d = 0` (`x in P_d(vartheta)`):**
    - `C_5^2`: **`1.000000`**
    - `C_7^2`: **`0.285898`** (vs. `c = 0.22463`)
    - `C_7^3`: **`0.211013`** (vs. `c = 0.10646`)
  - **Constrained Leakage Trade-Off `min Q_d(g)` on `P_d(vartheta)`:**
    - `C_7^2`: `0.25 -> 0.000000`, `0.30 -> 0.005513`, `0.35 -> 0.019686`, `0.40 -> 0.176502`, `0.42 -> 0.272374`.
    - `C_7^3`: `0.15 -> 0.000000`, `0.20 -> 0.000005`, `0.25 -> 0.002923`, `0.30 -> 0.016978`, `0.35 -> 0.049073`.
- **Exact Structural Consequence:** Every `{0, 1}` independent set at density `vartheta^d` automatically satisfies `Phi = 1` AND `Q_d = 0`. Even **dropping all `2^d`-clique constraints** and keeping only `x in [0, 1]^n` + `supp(g_hat) in B_{>=1}` appears to crush `Phi_box(Q_d = 0)` sharply downward with `d` (`0.350 -> 0.229`), whereas `C_5^2` stays locked at `1.000000`. Note: these are L-BFGS-B numerical optima, not yet global upper-bound certificates — certifying `max Phi_box(Q_d = 0) < 1` globally across all `d` is a sharp, clique-free formulation of Target (a)!

### Beta (`beta_clique_space_mixed_norms_and_vtK_atlas` — `20.001 s`, SHA-256 `37e1425366228cb6319569f9a810e9016b98f2c2f2a95b7b50ea495`)
- **Independent Check:** Verified `||B_tilde^T 1_I||_2^2 == |I|` on `C_7, Cbar_7, G_27`, `ge_psd >= alpha` + `CLARABEL`/`SCS` agreement on `C_5, C_7, Cbar_7, G_27`, and `rank(B)` on `Petersen, Paley_13, Kneser_7_2, G_27`.
- **Part A — Clique-Space Spectral Duals (`12` Graphs):**
  - `eq_psd`: collapses identically to fractional clique cover `bar_chi_f` (`C_5 = 2.5, C_7 = 3.5, Cbar_7 = 2.3333, G_27 = 9.0`; `P_3` infeasible).
  - `ge_psd`: **fails Gate 1** (`C_5 = 2.360680`, `C_5^2 = 5.901700 = 2.360680 * 2.5 > 2.360680^2`; `C_7 = 3.457714`, `C_7^2 = 12.102001 = 3.457714 * 3.5`; `C_7 x Cbar_7 = 8.068000 = 3.457714 * 7/3`).
  - `ge_op` & `eq_op` (signed symmetric `||Z||_{op}`): hit **exact `vartheta(G)`** on `C_5 (2.236068)`, `C_7 (3.317667)`, `Cbar_7 (2.109916)`, `H_8 (3.301694)`, `Hbar_8 (3.000000)`, `G_27 (9.000000)`, `C_5^2 (5.000000)`, `C_7^2 (11.006916)`, `C_7 x Cbar_7 (7.000000)`. (Close clique-space spectral duals as a route past `vartheta(C_7)`.)
- **Part B — `rank(B) < n` & `vartheta_K` Atlas (`9` Graphs):**
  - `C_5, C_7, Cbar_7, C_9, Cbar_9, Petersen, Paley_13, Kneser_7_2` ALL have full rank `rank(B) == n`, `1_I in im(B)`, and `vartheta_K == vartheta`.
  - **`G_27`** is the unique rank-deficient graph (`27x45`, `rank = 21`, `||BB^+1_I - 1_I||_2 = 1.7321`, `vartheta_K = infeas`). Zero atlas graphs satisfy `1_I in im(B)` with `vartheta_K < vartheta`.

## 2. Proposed Next Wave — Chunk 26 (Lightweight, Single-Threaded)

1. **Alpha (`alpha_b0_free_subset_and_box_Q0_certificate`):** Stress-test and certify Chunk 25's clique-free **`Phi_box(Q_d = 0)`** target (`1.000` on `C_5^2` vs. `0.350` on `C_7^2`, `0.229` on `C_7^3`)!
   - (a) Check `d = 4` (`C_7^4`, `2401` verts via `rfftn`, no dense `2401×2401` matrix!) — does `max Phi_box(Q_d = 0)` keep plunging below `0.229`?
   - (b) **Global exact check at `d = 2` (`49` verts):** Can ANY non-empty `{0, 1}` subset `S ⊆ Z_7^2` (NOT necessarily independent!) avoid `B_0 \ {0}`? Use `scipy.optimize.milp` (`HiGHS`) with `sum_{v in S} cos/sin(2pi xi . v / 7) == 0` for all `xi in B_0 \ {0}` (exact `24` equalities, `49` binary vars — solves in milliseconds!) and check `C_7^3` (`343` binary vars, `124` equalities) too!
   - (c) Derive/test the **exact `L^3` / `L^4` analytic moment inequality** for `x = c + g in [0, 1]^n` with `Q_d(g) == 0` (since `0 <= x <= 1` and `g^2` orthogonal to `B_0 \ {0}`!).
2. **Beta (`beta_non_clique_asymmetric_corner_pivot`):** Close clique-space `W`-matrix duals cleanly (Chunks 23–25 proved `W >= 0` collapses/infeasible, `F1 -> bar_chi_f`, `F2 -> 5.076`, `eq_psd -> bar_chi_f`, `ge_op/eq_op -> vartheta`). Pivot to a genuinely distinct **Target (b)** mechanism not yet closed in Buckets 1–44: test **non-symmetric 2-stage / fractional-degree-3 hypergraph-free corner** or **exact `H_8`/`C_7`/`Cbar_7` Vrana entropy-curvature optimization** searching the explicit missing `C(G)` body across `P_6, C_5, C_7, Cbar_7, H_8` for a 5-axiom-consistent tensor-closure signature!
3. **Gamma (`gamma_verifier`):** Independent zero-shared-code audit + SHA-256 invariance.
