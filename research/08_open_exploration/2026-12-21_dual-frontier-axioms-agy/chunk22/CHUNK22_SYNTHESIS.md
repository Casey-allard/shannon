# Chunk 22 — Synthesis (`Alpha-Full-Fourier-Profile-And-OA-Max` + `Beta-F29-DFT-And-NonCirculant-Rank8` + `Gamma-Verifier`)

- **Date:** 2026-12-23
- **Gamma-Verifier Verdict:** `OVERALL: PASS | failed=[]` (`16.613 s`, zero shared code, single-threaded, SHA-256 `208376c63425e81c2aaa85d4c6fdf381bf51a59fcfc0cb3baf95cbdfdf5a7e54`)
- **Host Safety:** Strictly sequential, `OMP/OPENBLAS/VECLIB/MKL/NUMEXPR_NUM_THREADS=1`, `CUDA_VISIBLE_DEVICES=""`, zero multiprocessing, `< 35 MB` RAM peak.

## 1. Verified Findings

### Alpha (`alpha_full_fourier_profile_and_oa_max` — `5.091 s`, SHA-256 `68eea2710b0940f1ba3db807040e424b540287a64290421fef66d4440af84650`)
- **Independent Check:** Direct `np.fft.fftn` matched all 5 audited codes (`C_5^4_lin`, `C_5^4_quad_kf`, `C_7^2_opt_10`, `C_7^3_M33`, `C_7^4_M108`) to `max_abs_diff = 2.487e-14`, `max_ewt_diff = 3.331e-16`.
- **Exact `T_max(d)` on the Lovász optimal face:**
  - `C_7` (`d=2..10`): `{2:1, 3:1, 4:2, 5:3, 6:3, 7:4, 8:4, 9:5, 10:6}` (`T_max(d)/d in [0.50, 0.60]` for `d >= 4`).
  - `C_5` control (`d=2..8`): `{2:1, 3:1, 4:2, 5:2, 6:2, 8:4}`.
- **Global `OA-(T_max + 1)` infeasibility:** Forcing `T_1 = ... = T_{t_fail} = 0` is **infeasible even without the `sum = vt_d - 1` constraint** (`vt'(OA-t_fail) = infeas`) for all `C_7` `d = 3..10` and `C_5` `d = 3..8`. On the optimal face, `min T_{t_fail}` grows exponentially: `1.299618 (d=3) -> 7.324599 (d=4) -> 24.867444 (d=5) -> 58.777377 (d=7) -> 118.942098 (d=9) -> 491.701189 (d=10)`.
- **Upper-edge Fourier localization:** Real `C_7^{2..7}` codes hug the **upper edge** of the optimal-face `E[wt]/d` band (`0.9692 -> 0.9101 -> 0.8788 -> 0.8729 -> 0.8480 -> 0.8453`, converging toward `6/7 = 0.8571`), whereas the Lovász product sits at the **exact lower edge** (`0.6784 -> 0.5263`, converging to `1 - vt/7 = 0.5260`). All 6 real `C_7` codes lie inside the band.

### Beta (`beta_fp_noncirculant_and_rational_factorization` — `8.470 s`, SHA-256 `8693a5c353519f638eab153fb73b90f91c5abee70c512d5820efc1c522dfc158`)
- **Verified Escalation — Strictly Sub-Multiplicative `F_29` Circulant Witness (`rand8_t240`):**
  - `support_S = [26, 5, 29, 15, 10, 17, 34, 21]`
  - `c_S = [2, 10, 2, 4, 3, 18, 22, 17]` mod `29` (using `omega = 7 mod 29`, exact order `7`)
  - Gamma's independent pure-Python reconstruction over `F_29` verified `row_0_0 = 1`, **`0/2,401` fitting violations** (all `392` non-edge zeros verified), and **exact `rank_{F_29} = 8 < 9 = minrk_{F_29}(Cbar_7)^2`**, proving `minrk_{F_29}^{circ}(Cbar_7^{*2}) <= 8`.
- **Exact Calibration (Zero Overclaim):**
  - `Cbar_7^{*2} = comp(C_7^2)` is the *co-normal* product (`alpha = omega(C_7^2) = 4`, `chi(C_7^2) >= chi_f(C_7^2) = 4.9`).
  - Rank `8` strictly beats the Kronecker square `3^2 = 9` among circulants without entering W32.3 (`sqrt(8) = 2.8284 > 2.2361`).
  - Directly bounding `Theta(Cbar_7)` requires fitting the *strong* product `Cbar_7^{boxtimes 2}` (`24` non-edges per vertex vs. `8` in `Cbar_7^{*2}`).
- **Other verified Beta results:**
  - `C_7` 1D (`841` asymmetric circulants over `F_29`): min rank `5` (`21` hit rank `5`).
  - `Cbar_7` 1D (`F_29`): `0/21` rank-2 circulants; `35/35` rank-3 circulants (`3` symmetric, `32` asymmetric).
  - `C_7^2` bidegree-(2,2) zero-set search (`841` 2-orbit + `2,000` random 8-pt + `500` structured 8-pt): stayed at `min_rank = 25` (`2orb_a4_b16`, `0` violations).
  - `Cbar_7^{*2}` real symmetric `L_1` relaxation: `||c||_1 = 49.000000`, `||c||_1 / ||c||_inf = 5.7543`, support size `10`.
  - Non-circulant alternating `U V^T` rank-8 completion search (`10` restarts × `20` sweeps): min violations `{p=2: 5, p=7: 9, p=13: 25}` (while `r=9` hits `0` immediately).

## 2. Proposed Next Wave — Chunk 23 (Lightweight, Single-Threaded)

1. **Alpha (`alpha_upper_edge_duality_and_oa_certs`):** Extract exact dual Delsarte-LP infeasibility certificates for `OA-(T_max + 1)` (`d = 3..10`), and map the exact **upper-edge optimal-face geometry** (`E[wt]/d >= 6/7 - eps`), including minimum low-weight shells and integrality/orbit-density tension vs. `M >= (vartheta - eps)^d`.
2. **Beta (`beta_f29_cbar7_strong_vs_conormal_minrk`):** (a) Probe `Cbar_7^{*2}` circulant ranks `5, 6, 7` over `F_29` and test whether `rand8_t240` lifts to `Q(zeta_7)` or is strictly modular; (b) attack the **strong product `Cbar_7^{boxtimes 2}`** (`25 x 49` `F_29`-DFT parity-check matrix) to test whether `minrk_{F_29}^{circ}(Cbar_7^{boxtimes 2})` drops below `9` (directly bounding `Theta(Cbar_7)`!).
3. **Gamma (`gamma_verifier`):** Independent zero-shared-code audit + SHA-256 invariance.
