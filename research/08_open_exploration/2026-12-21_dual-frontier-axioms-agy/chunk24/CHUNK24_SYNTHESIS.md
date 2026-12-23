# Chunk 24 — Synthesis (`Alpha-Optimal-Face-Idempotence-And-Q-Floor` + `Beta-Clique-Space-Signed-W-SDPs` + `Gamma-Verifier`)

- **Date:** 2026-12-23
- **Gamma-Verifier Verdict:** `OVERALL: PASS | failed=[]` (`21.776 s`, zero shared code, single-threaded, SHA-256 `24bce56680c3891716cedbe7bbaf080e97eec3260d2f6ab580a87d5011b08d5e`)
- **Host Safety:** Strictly sequential, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, zero multiprocessing, `< 40 MB` RAM peak.

## 1. Verified Findings

### Alpha (`alpha_optimal_face_idempotence_and_negativity` — `14.143 s`, SHA-256 `08e545fe65518d9af82cd3557f99ed0a889d34143a379b0207b17cfa87668037`)
- **Independent Check:** Verified `C_7^7_M3686` via independent `rfftn`, `P_d(vartheta)` feasibility of all 5 FW best endpoints, and direct `Q_d(g)` evaluation on all 4 stored minimizers.
- **Part A — `C_7^2..C_7^7` (`C_7^7_M3686` via `rfftn`):**
  - `norm_p2_B0` stays `Omega(1)` (`0.202918 -> 0.210607 -> 0.216779 -> 0.210918 -> 0.190802 -> 0.136065`), reaching **`51.2372x (3/7)^7`** at `d=7`.
  - **`R_B0 = ||Proj_{B0\{0}}(p_I^2)||_2 / ||u_I||_2`** climbs monotonically across **6 straight dimensions**: `0.7813 -> 0.8125 -> 0.8427 -> 0.8711 -> 0.8949 -> 0.9534`.
  - `neg_L1` reaches `0.779783`, `u_L1 = 1.60033`, `neg_L1 / u_L1` climbs monotonically toward `0.5`: `0.3472 -> 0.3926 -> 0.4332 -> 0.4554 -> 0.4736 -> 0.4873`.
  - `clique_max_p` climbs `1.16078 -> 1.32866 -> 1.50793 -> 1.77427 -> 1.74542 -> 1.86943` (`E_edge_p = -0.115877` at `d=7`).
- **Part B — Real Lovász Optimal Face `P_d(vartheta)` (FW Best Endpoints):**
  - `C_5^1`: `Phi=0.497058`, `Q_1=1.000000`; `C_5^2`: `Phi=1.000000`, `Q_2=0.000000`.
  - `C_7^1`: `Phi=0.491760`, `Q_1=1.000000`; `C_7^2`: `Phi=0.432757`, `Q_2=0.412308`; `C_7^3`: `Phi=0.368052`, `Q_3=0.083494`.
- **Part C — Decisive Theorem-Shaping Finding (`inf Q_d(g)` on `B_{>=1}`):**
  - `C_5^2`: `1.647e-31` (`0`).
  - `C_7^1`: `1.0000000000` (exact, since `2 * 3 == -1 in B_0`).
  - **`C_7^2`: `9.395e-13` (`0`); `C_7^3`: `1.404e-15` (`0`)** (`Q_tilde`: `1.536e-11`, `4.014e-16`).
  - **Consequence:** Pure Fourier support inside `B_{>=1}` alone does **NOT** forbid `g^2` from staying `B_0`-free for `d >= 2`. Any proof closing `Theta(C_7) < vartheta(C_7)` via `B_0`-leakage **must** couple `supp(g_hat) in B_{>=1}` with physical-space `x = c + g >= 0` and/or `2^d`-clique constraints `y_x <= 1`.

### Beta (`beta_clique_space_asymmetric_signed_corner` — `6.208 s`, SHA-256 `139420fa26aa379364c601590837f5a016331086841fdf376c6822f938a68487`)
- **Independent Check:** Verified `G_27` zero-conflict `alpha = 6` IS and `||B B^+ 1_I - 1_I||_2 = 1.732051`, exact `P_I^2 = P_I` / `Tr(P_I) = |I|` for `B_tilde` on `C_7, Cbar_7, G_27`, exact `B_tilde(C_7 x Cbar_7)` Kronecker closure, and `CLARABEL`/`SCS` agreement on `C_5, C_7, Cbar_7`.
- **Part A — Clique-Space Lovász SDP `vartheta_K(G)` (`X = B W B^T, W >= 0`):**
  - Exact equality `vartheta_K == vartheta` on `C_5 (2.236068)`, `C_7 (3.317667)`, `Cbar_7 (2.109916)`, `H_8 (3.301694)`, `Hbar_8 (3.000000)`.
  - On **`G_27` (`27x45`, reduced rank `r = 21`)**, `1_I` is **not** in `im(B)` (`proj_err = sqrt(3) = 1.732051`), and `vartheta_K(G_27)` is **infeasible** (`SCS: infeasible`, `CLARABEL: SolverError`).
- **Part B — Normalized Clique-Projection Signed-`W` Nuclear-Norm Duals (`F1`, `F2`, `F3`):**
  - **`F1` (`diag(B_tilde W B_tilde^T) == 1`):** Passes Gates 1 & 2, fails Gate 3 (`C_5 = 2.500000`, `C_7 = 3.500000`, `Cbar_7 = 2.333333`, `G_27 = 9.000000`, `0.0%` neg entries; `C_5^2 = 6.25, C_7^2 = 12.25, C_7 x Cbar_7 = 8.1667`). Collapses to fractional clique cover `bar_chi_f(G)` on VT graphs (`P_6 = 3.333333 > 3`).
  - **`F2` (`diag = 1, nonedge = 0`):** Passes Gates 1 & 2, fails Gate 3 (`C_5 = 3.229490`, `C_7 = 5.076465`, `Cbar_7 = 3.293883`, `G_27 = 21.000000`, `28.6%–71.1%` neg entries; strictly multiplicative on `C_5^2, C_7^2, C_7 x Cbar_7`).
  - **`F3` (`B_alpha = D_k^{-1/2} B diag(|Q|^alpha)`):** Exact analytic identity `||P_I||_{op} = max_{v in I} (1/d_K(v)) sum_{Q ni v} |Q|^{2 alpha}` verified across `alpha in {-0.5, 0.0, 0.5}`.

## 2. Proposed Next Wave — Chunk 25 (Lightweight, Single-Threaded)

1. **Alpha (`alpha_constrained_Q_floor_with_positivity`):** Directly act on Chunk 24 Part C's lesson (`inf Q_2 = inf Q_3 = 0` without positivity/cliques): compute the exact **constrained leakage floor `inf_{x = c + g in P_d(vartheta)} Q_d(g)`** (and `min ||Proj_{B0\{0}}(g^2)||_2` subject to `x >= 0, y_x <= 1`, **and** the **truncated `x >= 0`-only** relaxation vs. **`y_x <= 1`-only** relaxation!) across `C_5^2` vs. `C_7^1, C_7^2, C_7^3, C_7^4` to pinpoint the **exact minimal physical constraint** that kills the `Q_d = 0` kernel-band functions!
2. **Beta (`beta_non_psd_operator_norm_on_clique_space`):** Notice `F1` (`||W||_{S_1}`) collapses to `bar_chi_f` and `F2` (`diag=1, ne=0`) rises to `5.076`. Test the **hybrid non-PSD / `F1`→`vartheta` interpolation**: (a) **primal-dual `W = W_p - W_m` with `Tr(W_p) - Tr(W_m)` / mixed `(S_1, S_inf)` clique-space norm**, AND (b) **exact structural characterization of the `G_27` `rank(B)=21` obstruction** (`vartheta_K` on `K_3`-rich vs. triangle-free graphs — specifically testing whether `vartheta_K` is **strictly stronger than `vartheta`** on any `G` where `1_I` lies in `im(B)` but `X_th` does not!).
3. **Gamma (`gamma_verifier`):** Independent zero-shared-code audit + SHA-256 invariance.
