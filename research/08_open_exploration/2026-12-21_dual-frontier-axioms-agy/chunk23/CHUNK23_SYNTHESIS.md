# Chunk 23 — Synthesis (`Alpha-Kernel-Projection-Idempotence` + `Beta-H8-Poset-And-Clique-Functor` + `Gamma-Verifier`)

- **Date:** 2026-12-23
- **Gamma-Verifier Verdict:** `OVERALL: PASS | failed=[]` (`1.866 s`, zero shared code, single-threaded, SHA-256 `e5e55c9dbd3f9fc281abaa944277b985ac274738346051dad2cd73e633373bd5`)
- **Strategic Refocus:** Dropped `F_p` Haemers `minrk` completely; both teams directly attacked $\Theta(C_7) < \vartheta(C_7)$ Targets (a) and (b).
- **Host Safety:** Strictly sequential, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, zero multiprocessing, `< 35 MB` RAM peak.

## 1. Verified Findings

### Alpha (`alpha_kernel_projection_idempotence` — `0.059 s`, SHA-256 `c7314d435e7fa29cf528c5ad0b9cb1d47c6900388dfe69367a8ff642c165ccd3`)
- **Independent Check:** Direct spatial-domain `2^d`-clique convolution (no FFT convolution) matched all 5 audited codes (`C_5^4_lin`, `C_5^4_quad_kf`, `C_7^2_opt_10`, `C_7^3_M33`, `C_7^4_M108`) to **`max_abs_diff = 4.441e-16`**.
- **Exact `C_5` Null Separation:** All 5 `C_5` codes (linear + all 3 nonlinear keyed-flat `C_5^4` codes) hit `max_null_defect = 6.661e-16` across `norm_u`, `norm_p2_B0`, `neg_L1`, `|clique_overshoot_p|`, and `|E_edge_p|`.
- **FLAGGED SIGNAL — Non-Decaying Nonlinear `B_0`-Idempotence Defect on `C_7^{2..6}`:**
  Decomposing `1_I = p_I + u_I` (`p_I` orthogonal projection onto `B_0 \ {0} = 0`; `u_I` exact `B_0` leakage), the exact nonlinear identity `Proj_{B0\{0}}(p_I^2 + 2 p_I u_I + u_I^2) = u_I` exhibits:
  - `norm_p2_B0` stays `Omega(1)` (`0.202918 -> 0.210607 -> 0.216779 -> 0.210918 -> 0.190802`), beating the `(3/7)^d` local-conditioning wall by **`1.1048x (d=2) -> 2.6755x (d=3) -> 6.4258x (d=4) -> 14.5880x (d=5) -> 30.7924x (d=6)`**.
  - `R_B0 = ||Proj_{B0\{0}}(p_I^2)||_2 / ||u_I||_2` climbs monotonically: `0.781287 -> 0.812513 -> 0.842729 -> 0.871141 -> 0.894892`.
  - Physical negativity `neg_L1(p_I)` climbs monotonically: `0.163474 -> 0.260587 -> 0.433245 -> 0.599043 -> 0.816737`.
  - `2^d`-clique overshoot `clique_max_p` reaches `1.16078 -> 1.32866 -> 1.50793 -> 1.77427 -> 1.74542` (vs. exact `1.00000` on all 5 `C_5` codes).
  - `E_edge_p = Psi_p - Phi_p` remains negative past the `exp121` `d=5` sign flip (`-0.021873 -> -0.026093 -> -0.036643 -> -0.024270 -> -0.098156`), showing negative entries of `p_I` absorb the edge energy on real codes.
- **Exact Caveat:** On real `C_7^{2..6}` codes, `M < vartheta^d` so `u_I != 0` (`norm_u = 0.2597 -> 0.2132`). Certifying a `Theta(C_7) < vartheta(C_7)` theorem requires turning the nonlinear `p_I >= 0` + `y_p <= 1` + `p_I^2 = p_I` tension on **`P_d(vartheta - eps)`** (where `u_I` is bounded by `Delta_theta`) into a dimension-uniform lower bound on `||u_I||` or upper bound on `Phi_d`.

### Beta (`beta_h8_nonpolar_poset_and_clique_functor` — `0.654 s`, SHA-256 `82d77ce499a79e1762a93cba9aaf7329cc07ec2a2b1cb8da321db6318cd490d5`)
- **Independent Check:** Verified `H_8 <= C_7` co-homomorphism `f0 = [0, 3, 1, 4, 6, 2, 2, 5]`, zero-conflict independence of all 11 cross-product MILP witnesses, exact Kronecker maximal-clique identity `|K(C_7 x Cbar_7)| = 49 = 7 * 7`, exact `B W^* B^T == X_th` reconstruction on `C_5, C_7, Cbar_7`, `rank(B(G_27)) = 21`, and `dual_nonneg_collapse_check` on `C_7, Cbar_7`.
- **Part A — `H_8`-Augmented Bare-Axiom Poset:**
  - Unique co-homomorphism `H_8 <= C_7` mod `D_7` (`14` total, fibers `[1,1,2,1,1,1,1]`); `0` co-homomorphisms `Hbar_8 <= Cbar_7`.
  - Exact cross-product `alpha`: `H_8 x C_7 = 10`, `Hbar_8 x C_7 = 9`, `H_8 x Cbar_7 = 6`, `H_8 x Hbar_8 = 9`, `H_8 x C_5 = 7`, `Hbar_8 x C_5 = 6`, `H_8^2 = 10`, `Hbar_8^2 = 9`, `C_7^2 = 10`, `C_7 x Cbar_7 = 7`, `Cbar_7^2 = 4`.
  - Uniform pullback pinch from `H_8` gives `phi(C_7) >= 3.130495` (from `H_8 x C_5`), below `vartheta(H_8) = 3.301694`; clique pullback max is `1.000000` (from `H_8 x Hbar_8`).
- **Part B — Maximal-Clique Kronecker Functor & Signed-`W` Necessity:**
  - Exact Kronecker functor `B(G boxtimes H) = (B(G) kron B(H)) P` holds identically on `C_5^2 (25)`, `C_7^2 (49)`, and `C_7 x Cbar_7 (49)`.
  - Lovász clique pullback `W^* = B^+ X_th (B^+)^T`: `C_5` (`det B = -2`, `min = -0.211803`, `40.0%` neg), `C_7` (`det B = -2`, `min = -0.242149`, `57.14%` neg), `Cbar_7` (`det B = -3`, `min = -0.167454`, `57.14%` neg). On **`G_27` (`27x45`, `rank = 21`)**, `B` cannot represent the 6D `-5` eigenspace of `X_th` (`recon_fro_err = 0.272166`), yet the projected `W^*` is **100% entrywise positive** (`min = +0.000494`).
  - **Signed-`W` Necessity Proof:** Primal `phi_{W>=0}(G)` is infeasible on all 12 tested graphs (`0` allowed pairs on `K_2, P_3, C_5, Cbar_7, Hbar_8, G_27, C_5^2`; only `Tr = 0` disjoint clique pairs on `P_6, C_7, H_8, C_7^2, C_7 x Cbar_7`). Dually, on all 9 base graphs, **every** distinct pair of maximal cliques contains a non-edge (`dual_nonneg_forces_diag_all = True`), so dual `W >= 0` with `(B W B^T)_{nonedge} = 0` forces `W` diagonal, collapsing identically to fractional clique cover `bar_chi_f(G)`.

## 2. Proposed Next Wave — Chunk 24 (Lightweight, Single-Threaded)

1. **Alpha (`alpha_optimal_face_idempotence_and_negativity`):** Take the Chunk 23 signal (`norm_p2_B0` at `30.79x (3/7)^6`, `R_B0 -> 0.895`, `neg_L1 -> 0.817`) straight onto the **real Lovász boundary `P_d(vartheta)`** and **`C_7^7_M3686`**: (a) measure exact `norm_p2_B0`, `neg_L1`, and `clique_max_p` on `P_d(vartheta)` (`d=1..4` via exact `B_d`-symmetrized / FW feasible points + `C_7^7_M3686` via `7^7` FFT = `< 13 MB`), testing whether the `B_0`-free cone *forces* `neg_L1(p) >= c > 0` or `||Proj_{B0}(p^2)||_2 >= c > 0` for any `p` with `p >= 0`, `y_p <= 1`; and (b) test the exact **signed-negativity coupling** `sum_{v} |p_I(v)|` vs. `||u_I||_2` across `d = 2..7`!
2. **Beta (`beta_clique_space_asymmetric_signed_corner`):** Exploit the verified exact Kronecker functor `B(G boxtimes H) = (B(G) kron B(H)) P` and the **signed-`W` necessity theorem**: test **non-PSD / asymmetric clique-space dual constraints** that break `E`-vs-`E_bar` symmetry via clique degree `d_K` (`C_7: 2` vs `Cbar_7: 3`, `G_27: 5`) directly against the 3-gate `W32.3` suite (`K_2, P_3, P_6, C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7 x Cbar_7, G_27`), specifically (i) `l_1`-nuclear / `entrywise-|W|` clique-space norms vs. `X_th`, and (ii) checking whether the `B`-projected kernel drop seen on `G_27` (`rank 21/27`) generalizes to any `otimes`-closed clique-quotient functor!
3. **Gamma (`gamma_verifier`):** Independent zero-shared-code audit + SHA-256 invariance.
