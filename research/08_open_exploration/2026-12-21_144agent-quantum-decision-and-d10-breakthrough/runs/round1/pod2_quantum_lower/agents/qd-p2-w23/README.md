# qd-p2-w23 — second-order saddle escape / Newton-CG refinement at d=7..11

**Pod 2 (quantum lower), Round 1. All results numerical only; no `<1e-12` survivor, no m=11 `povm_code` manifest, no exact/cyclotomic lift claimed.**

## What was done

1. **Factor-manifold Hessian engine** (`scripts/hesslib.py`, `scripts/optlib.py`)
   for `Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2` with equal-sum frame
   normalization `W_i = Q_i diag(lam)`, `Q_i in St(49K,r)`, `||lam||=1`,
   `rho = diag(lam^2)`, `Tr rho = 1` (`K=1` = projective rank-one-per-site
   frames; `K>1` = general block-frame PSD ensembles).
   - Analytic Riemannian gradient; Hessian-vector product by central
     differences of the projected gradient along the polar retraction.
   - Exact gauge nullspace `U(1)^m x U(1)^r` (rank `m+r-1`, e.g. 17 at r=7)
     removed analytically before Lanczos.
   - Full-reorthogonalization Lanczos for the smallest Hessian eigenvalues;
     Steihaug trust-region Newton-CG with HVP, including negative-curvature
     boundary steps; line search along negative eigenvectors.
   - Validation (`scripts/validate_hess.py`, `outputs/validate_hess.json`):
     gradient vs finite difference max rel err `4.19e-08`; HVP symmetry rel
     asymmetry `5.38e-11`; dense Hessian at m=3,r=2 matches Lanczos
     eigenvalues to `1.04e-10` (largest eig diff `8.66e-10`).

2. **Bounded frame runs r = 7..11 (plus r=12)** (`scripts/run_frames.py`,
   `outputs/frames_results.json`, `outputs/logs/run_frames.log`).
   Seeds are the better of the prior W01/W07 first-order frame optima.
   Each rank: Hessian spectrum -> 10 outer trust-region Newton-CG iterations
   -> Hessian spectrum at the refined point.  No explicit negative-curvature
   escape was needed after TR (all min eigenvalues were above the `-1e-5`
   escape threshold; at r=11/12 the TR negative-curvature CG steps themselves
   followed the seed's negative modes).

   | r | min Hess eig at seed | min Hess eig after TR (Ritz res) | Fo seed -> final | residual metric seed -> final | gnorm seed -> final |
   |---:|---:|---:|---:|---:|---:|
   | 7 | +1.43e-07 | **+3.10e-07** (4.3e-05) | 0.163277720 -> 0.163275162 | 3.0597e-03 -> 3.0482e-03 | 2.56e-03 -> 3.75e-05 |
   | 8 | -2.18e-07 (noise) | **+9.68e-08** (2.7e-05) | 0.140731265 -> 0.140644617 | 2.1248e-03 -> 2.0390e-03 | 3.38e-02 -> 8.98e-04 |
   | 9 | +2.02e-07 | **+3.47e-07** (2.4e-05) | 0.123458338 -> 0.123457770 | 1.3988e-03 -> 1.3914e-03 | 1.21e-05 -> 1.07e-05 |
   | 10 | +2.07e-07 | **+1.92e-07** (1.9e-05) | 0.110001081 -> 0.110000864 | 1.0141e-03 -> 1.0123e-03 | 5.24e-06 -> 6.91e-06 |
   | 11 | **-1.220e-04 (saddle)** | -5.51e-08 (2.4e-05) | 0.104420150 -> 0.104307784 | 1.4136e-03 -> 1.7219e-03 | 8.91e-03 -> 9.67e-04 |
   | 12 | **-5.327e-05 (saddle)** | -7.60e-07 (4.3e-05) | 0.097684959 -> 0.097485855 | 1.8742e-03 -> 2.1046e-03 | 2.97e-02 -> 2.88e-04 |

   Interpretation: r=7,8,9,10 are (weakly) locally minimal in the tested
   directions: the smallest Ritz values are `~1e-7..3e-7`, i.e. essentially
   flat (next eigenvalues `~1.5e-4..4e-4`), with no negative curvature above
   numerical resolution.  r=11 and r=12 seeds are **saddles**: λ_min =
   -1.22e-4 and -5.33e-5 with eigenvector Ritz residuals 2.7e-4/4.1e-4.
   Trust-region Newton-CG followed the negative curvature and lowered Fo by
   1.12e-4 and 1.99e-4 respectively, driving |λ_min| down to ≲1e-6.
   However the **cross-product residual metric increased** at r=11/12
   (1.41e-3 -> 1.72e-3 and 1.87e-3 -> 2.10e-3): these are escapes to lower
   Fo, not lower `verify_ensemble` residual.  Direct FD curvature checks at
   the final points agree with HVP in magnitude (e.g. r=7: 3.68e-7 vs
   3.10e-7; r=12: -7.51e-7 vs -7.60e-7; at r=11 both ~1e-7 while gradient
   non-stationarity makes the FD sign unreliable at this scale).
   Best frame residual among our saved final arrays: r=10 at `1.0123e-3`
   (all frame residuals are ~1e-3, far above 1e-12).

3. **Direct general-PSD beta-space Hessian** (`scripts/betalib.py`,
   `scripts/run_beta.py`, `outputs/beta_results.json`,
   `outputs/logs/run_beta.log`).
   Objective `F2(beta) = sum_{i<j,u~v} ||beta_i^u beta_j^v||_F^2`, Hermitian
   beta coordinates, tangent space `{sum_u h_i^u common, Tr = 0}`, analytic
   gradient `G_i^u = {beta_i^u, D_i^u}`, HVP by central differences of the
   analytic gradient, full-reorthogonalization Lanczos.  A pre-run check
   caught and fixed a trace-projection bug; after the fix: gradient FD rel
   err `~1.6e-8`, HVP symmetry rel asymmetry `6.3e-11` (eta=1e-5), projection
   idempotence residual `7.2e-18`.
   Seeds: W08 polished rank-2 r=9..12, W08 GNS r=16, W08 r=5/r=3, Gc d4
   (r=16), d5 (r=25), d6 (r=36) seeds from same-pod `qd-p2-w04`, and the
   W06 polished d4/d5/d6 seeds (r=16/25/36).  For boundary seeds with
   negative min eig the seed was PSD-projected first (`gc_r25_d5`,
   `gc_r36_d6`; `w06_polished_d6` already numerically PSD).
   **Result: no negative Hessian eigenvalue was found for any seed; ZERO
   negative-curvature escapes triggered; F2 and all residual metrics are
   unchanged from the seeds.**  Observed smallest Ritz values (k smallest):

   | seed | r | smallest Hessian Ritz values | min residual metric |
   |---|---:|---|---:|
   | w08_w02_r3 | 3 | 1.1e-13 (U(3) gauge), 3.86e-3, ... | 8.0555e-05 |
   | w08_w05_r5 | 5 | ~0 (U(5) gauge), ~0, 1.396e-3, ... | 3.7258e-05 |
   | w08_w07_r9_s2 | 9 | ~1e-13 (gauge), 1.43e-5 (res 1.3e-4), 4.23e-4, ... | 1.5813e-05 |
   | w08_w07_r10_s2 | 10 | ~0 (gauge), 3.48e-4, ... | 1.4903e-05 |
   | w08_w07_r11_s2 | 11 | ~0 (gauge), 2.88e-4, ... | 1.1931e-05 |
   | w08_w07_r12_s2 | 12 | ~0 (gauge), 2.42e-4, ... | 1.0597e-05 |
   | w08_gns_r16 | 16 | 8.81e-8 (res 2.6e-7), 3.62e-6, 8.54e-6, 1.66e-5 | 9.7551e-06 |
   | gc_r16_d4 | 16 | 5.02e-5, 5.06e-5, 7.12e-5, 8.70e-5 | 3.2636e-05 |
   | w06_polished_d4 | 16 | 1.0e-11, 1.2e-11, 3.1e-11, 1.5e-9 (boundary, all ≥0) | 7.1692e-06 |
   | gc_r25_d5 | 25 | 3.78e-5, 4.66e-5, 5.19e-5, 6.29e-5 | 1.6759e-05 |
   | w06_polished_d5 | 25 | 3.3e-12, 8.76e-6, 1.12e-5, 1.22e-5 | 4.0337e-06 |
   | gc_r36_d6 | 36 | 2.66e-5, 3.47e-5, 4.71e-5 | 1.1742e-05 |
   | w06_polished_d6 | 36 | 2.55e-8 (res 2.5e-7), 4.02e-6, 9.82e-6 | **2.5093e-06** |

   The near-zero modes for r≤12 are the simultaneous-unitary `U(r)` gauge
   orbit (`beta_i^u -> U beta_i^u U^*`); they are expected and harmless.
   All nonzero curvature is positive within Ritz accuracy.  Note Ritz
   residuals at r=9/r=16/r=36 (1e-4..1e-5) mean the very small positive
   eigenvalues are not resolved to high precision; this is numerical
   evidence of local minimality in the tested basins, not a global claim.
   Best residual overall remains the prior W06 polished d6 seed at
   `2.5093447466420677e-06`; our runs did not improve it.

## Bottom line

- **No m=11 code found; no residual below `1e-12`; `alpha*(C7⊠2) in {10,11}` unchanged.**
- Projective frames r=11 and r=12 are **saddles** in Fo (negative Hessian
  curvature); trust-region Newton-CG escaped them to lower Fo (by 1.1e-4 and
  2.0e-4) with |λ_min| collapsing to ≲1e-6, but `cross_product_fro_max`
  increased, so no improved verified residual.
- Projective frames r=7..10 and all 13 general-PSD beta seeds tested are
  **local minima** (no negative curvature detected above roundoff/Ritz
  resolution); therefore negative-curvature saddle escape cannot reduce
  their residuals.
- Best `verify_ensemble` residual among saved arrays:
  `2.5093447466420677e-06` (`outputs/arrays/beta_w06_polished_d6_final.npz`,
  unchanged copy of prior W06 polished d6 seed, verified in
  `outputs/beta_results.json`).

## Scripts / outputs / files

- `scripts/hesslib.py`, `scripts/optlib.py`, `scripts/betalib.py` — engines
  (verified gradient/HVP/Lanczos/trust-region).
- `scripts/validate_hess.py`, `scripts/validate_beta.py` — validation
  scripts (`outputs/validate_hess.json`; beta post-fix values in this README;
  stale pre-fix beta validation JSON was removed).
- `scripts/inventory.py` — prior-seed residual audit (`outputs/inventory.json`).
- `scripts/run_frames.py`, `scripts/run_beta.py` — bounded production runs.
- `outputs/frames_results.json`, `outputs/beta_results.json`,
  `outputs/validate_hess.json`, `outputs/inventory.json`.
- `outputs/logs/run_frames.log`, `outputs/logs/run_beta.log`,
  `outputs/logs/inventory.log`, `outputs/logs/validate_hess.log`.
- `outputs/arrays/frame_r{7,8,9,10,11,12}_final.npz` — `Q, lam, rho, betas`.
- `outputs/arrays/beta_<seed>_final.npz` — `rho, betas` for all 13 seeds.

## Honesty / scope

All numbers are float64 numerical results; no candidate is an exact code or
certificate.  The exploratory second-order analysis is bounded and does not
prove global non-existence of an m=11 ensemble.  No files were modified
outside `agents/qd-p2-w23/`; the prior campaign and other pods' outputs were
read-only.  No `<1e-12` claim is made.
