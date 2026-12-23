# Chunk 26 — Synthesis (`Alpha-Galois-Closure-And-d4-Q4-Zero` + `Beta-Vrana-PLambda-Corridor-And-CSchur` + `Gamma-Verifier`)

- **Date:** 2026-12-23
- **Gamma-Verifier Verdict:** `OVERALL: PASS | failed=[]` (`25.493 s`, zero shared code, single-threaded, SHA-256 `bae43928f0ea42337dc3cb8aea840bbd52d6e83e282660cd59e14588127c8c66`)
- **Host Safety:** Strictly sequential, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, zero multiprocessing, `< 35 MB` RAM peak.

## 1. Verified Findings

### Alpha (`alpha_b0_free_subset_and_box_Q0_certificate` — `21.603 s`, SHA-256 `788f348db5d8c17d79708c10349a3b4ead7b97cae736ad2b851e7b7893aae4b0`)
- **Independent Check:** Independently enumerated `|S_3(d)|`, verified `N(xi)` integrality (`max_rel = 3.09e-14`), verified `Z_7^3` linear `B_0`-free subset (`max |F[B0]| = 1.67e-15`), and independently verified `d=4` `rfftn` `Phi_box`/`Phi_both` witnesses.
- **Part A — Galois-Closure Band & Algebraic-Integer Norm Theorem:**
  - `S_3(d) = 7^d - 3*5^d + 3*3^d - 1` (`0` at `d=1,2`, `48` at `d=3`). On real `C_7^{2..7}` codes, the Parseval share in the Galois-escaped band `S_3(d)` climbs steadily:
    `0.00000 (d=2) -> 0.08856 (d=3) -> 0.43065 (d=4) -> 0.61239 (d=5) -> 0.67341 (d=6) -> 0.76946 (d=7)`.
  - **Algebraic-Integer Norm `N(xi) = |F(xi)|^2 |F(2xi)|^2 |F(3xi)|^2 in Z_{>=0}`:**
    **Zero** frequencies in `B_0 \ {0}` hit `N(xi) = 0`: **`0/24` (`d=2`), `0/124` (`d=3`), `0/624` (`d=4`)**!
    Instead, real codes dodge Lovász's `B_0 = 0` wall via **algebraic units in `Z[zeta_7]`** (`N = 1`), e.g.:
    - `C_7^3_M33`: `[0.012082, 6.780167, 12.207751]` (`N = 1`)
    - `C_7^4_M108`: `[0.018786, 1.342895, 39.638318]` (`N = 1`).
- **Part B — Exact `HiGHS` Binary MILP (`B_0`-Free `{0, 1}` Subsets):**
  - `Z_7^2`: **No** non-empty `B_0`-free `{0, 1}` subset exists (`HiGHS Status 8: Infeasible`).
  - `Z_7^3`: Linear subset `S = {x1 + 2x2 + 3x3 == 0 mod 7}` (`|S| = 49`) is exact `B_0`-free (`max |F[B0]| = 1.67e-15, Q_3 = 7.98e-33`), **yet NO non-empty independent set of `C_7^3` is `B_0`-free** (`HiGHS Status 8: Infeasible`).
- **Part C — Matrix-Free `rfftn` `d = 4` (`C_7^4`, `2,401` verts, `1,776` real vars):**
  - **`max Phi_box(Q_4 = 0) = 0.060334`** (`Q_4 = 1.393e-14`), plunging sharply across `d`:
    **`0.350171 (d=2) -> 0.229132 (d=3) -> 0.060334 (d=4)`** (only `+0.00987` above the flat baseline `c = (vt/7)^4 = 0.05046`!).
  - **`max Phi_both(Q_4 = 0) = 0.060196`** (`0.285898 -> 0.211013 -> 0.060196`).

### Beta (`beta_vrana_plambda_corridor_and_nonpolar_poset` — `2.322 s`, SHA-256 `f7c86d6df9f1b6e24ab3be2c191011f45d58e258f64e8aaca7486f499b7ae0cf`)
- **Independent Check:** Verified duality anchors, slack bounds across all `101` grid points, `H_8` pushforward monotonicity, and `C_Schur(K_2) = 2`.
- **Part A — Exact 7th-Vertex `P_lambda` Entropy-Curvature Corridor:**
  - `F_TH(C_7, P_lambda) + F_TH(Cbar_7, P_lambda) == H(P_lambda)` holds to `10^-8` across all `101` grid points (`min = -9.571e-9, max = +2.554e-8`).
  - Anchors: `lambda=0: (log2 3, log2 2)`; `lambda=1/7: (1.730169, 1.077186)`; `lambda=1: (0, 0)`.
  - `H_8` pushforward curve (`f0 = [0, 3, 1, 4, 6, 2, 2, 5]`): `max(F_TH(C_7, f0_* P) - F_TH(H_8, P)) = 0.041748` bits (`0.0` monotonicity violation).
- **Part B — Non-Polar W32.3 Box & `C_Schur` Lemma:**
  - Surviving non-polar W32.3 vertices: `[3.258841, 2.148003]`, `[3.258841, 2.236068]`, `[3.317667, 2.109916]`, `[3.317667, 2.236068]`.
  - Exact `C_Schur` lemma verified: `K_2 = 2.000000, C_5 = 5.000000, C_7 = 7.000000` (via Cauchy–Schwarz `Tr(M) Tr(M^{-1}) >= n^2`).

## 2. Proposed Next Wave — Chunk 27 (Lightweight, Single-Threaded)

1. **Alpha (`alpha_galois_unit_am_gm_and_d5_Q5_zero`):** Exploit Chunk 26's **algebraic-unit `N(xi) >= 1` discovery** (`0/624` zeros in `B_0`, min `|F|^2 = 0.012` paired with conjugates `6.8, 12.2` / `1.3, 39.6`!):
   - (a) Apply **AM–GM** to every Galois triple `{xi, 2xi, 3xi}` with `xi in B_0 \ {0}`: `|F(xi)|^2 + |F(2xi)|^2 + |F(3xi)|^2 >= 3 N(xi)^{1/3} >= 3`, and check the **exact Galois-triple Parseval floor** on `C_7^{2..5}` (and test whether coupling `N(xi) >= 1` with Lovász's weighted spectral bound `sum_{B0} K_Lov |F|^2 <= 7^d M (1 - M/vt^d)` forces a positive asymptotic deficit!).
   - (b) Extend matrix-free `rfftn` `max Phi_box(Q_d = 0)` to `d = 5` (`C_7^5`, `7^5 = 16,807`, `< 5 MB` RAM) to confirm whether `0.350 -> 0.229 -> 0.060` collapses straight to `c = (vt/7)^5 = 0.0239`.
2. **Beta (`beta_vrana_plambda_corridor_perturbation`):** Directly use Chunk 26's exact `F_TH(C_7, P) + F_TH(Cbar_7, P) == H(P)` baseline to test **asymmetric convex perturbations of `TH(Gbar)`** in the 7th-vertex `(a, c)` 2D plane (`b = (a,...,a,c)`) obeying exact `P_lambda` concavity + co-homomorphism pullback `P_6 <= C_7` + `Cbar_7 <= C_5` + `H_8 <= C_7`, pinpointing the exact curvature shape required for `Delta_7(1/7) < 0`.
3. **Gamma (`gamma_verifier`):** Independent zero-shared-code audit + SHA-256 invariance.
