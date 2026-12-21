# qd-p2-w09 — d=8 local-dimension projective and block-frame search

**Agent:** `qd-p2-w09` (Pod 2, quantum alpha*(C7⊠²)=11 lower construction)
**Assignment:** expand the local Hilbert dimension to d=8 (rank r=8):
(a) rank-one-per-site projective frames `W_i` (49×8 complex / real);
(b) general PSD block-frame ensembles with factor rank s=2..8;
(c) real vs complex; compare with d=7 and d=6 calibration.
**Scope:** all writes are confined to this agent directory;
prior campaign artifacts were read-only inputs.

## Headline (honest, numerical only)

- **No m=11 zero-error POVM code found; no candidate is within 7 orders of magnitude of the 1e-12 witness threshold; no `povm_code` manifest was written.**
- **Best saved d=8 residual:** `r=8, K=8` complex block-frame (`PRIOR`-free random seed + Adam
  cross-product objective): `residual_metric = cross_product_fro_max = 2.840272e-05`,
  `Fo = 2.517426`, `sum_residual = 3.89e-16`, `min_eig_beta = +2.05e-06`,
  `min_eig_rho = +0.12492`, `trace_rho = 1.0`.
  Independently re-verified with the copied prior `common.verify_ensemble`
  (`c7sq.verify_ensemble`): `feasible_numeric_1e-12 = False`.
  This improves the prior best saved r=8 candidate (W05 round-2
  `1.469897e-04`) by **5.17×**, and also beats the prior best saved rank-5
  candidate `4.7421e-05` by **1.67×**.
- **Best rank-one-per-site projective frame at d=8 (K=1):**
  `residual = 3.148924e-04` from a Weyl–Heisenberg clock/shift orbit seed
  (`weyl`, random fiducial) + Riemannian GD; improves the prior r=8 rank-one
  best (`2.4176e-03`, W11 round-2 block-frame r8) by **7.7×**.
  Best K=1 real: `1.113115e-03`.
- **Best real block frame at d=8:** `1.226782e-04` (K=8, random real + RGD).
- **Prior-array embeddings into d=8:** embedding the prior r=5 candidate gives
  `4.7413e-05` at K=5,6,7,8 (the new 3 dimensions remain tiny, `lambda_min^2 ~3.3e-5`);
  this is essentially the prior r=5 basin carried into r=8, not a new d=8 minimum.
- **Calibration:** with the same search driver, best r=7 is `4.7414e-05`
  (prior r=5 embedding into r=7), native random/DFT r=7 K=4 `1.8255e-04`,
  r=7 K=7 random real `1.9314e-04`; r=6 best `4.7414e-05` (r=5 embedding K=6),
  native r=6 K=3 random `3.0890e-04`, r=6 K=1 DFT `3.9326e-04`.
- **Status remains:** `alpha*(C7⊠²) ∈ {10,11}`; all arrays are numerical
  near-candidates only and **must not** be described as codes/certificates.

## Methods

- **Exact-sum block-frame engine** (`scripts/engine.py`): frames
  `W_i = Q_i diag(lam)` with `Q_i^* Q_i = I_r`, `lam >= 0`, `||lam||_2=1`,
  `rho = diag(lam^2)`, factor rank `K` rows per vertex (`beta_i^u = Y_i^u Y_i^{u*}`).
  Sum constraint `sum_u beta_i^u = rho` is exact by construction (residual ~1e-16).
  Objectives:
  - `Fo = 2∑_{i<j} ||MK ∘ (W_i W_j^*)||_F^2` (trace surrogate);
  - `Fcross = ∑_{i<j,u,v} M_uv ||beta_i^u beta_j^v||_F^2` and its exact
    analytic Riemannian gradient (validated by finite differences, rel. err ~8e-9);
  - weighted cross objective for IRLS/minimax experiments.
- **Optimisers:** Riemannian gradient descent with Armijo backtracking on the
  product Stiefel manifold × positive sphere (used for the multi-start sweep),
  Adam with analytic gradients, and exact-sum projection. Adam sensitivity:
  large lr (1e-4..3e-3) degraded the cross metric, while lr=2e-4 for 250
  steps on the random r=8 K=8 seed reduced the cross residual
  8.92e-5 → 2.84e-5.
- **Seeds (104 main sweeps across r=8,d=7,d=6):**
  random Haar complex/real frames (uniform lam); DFT/clock-phase frames
  (random and structured frequencies on Z7²); Weyl–Heisenberg clock–shift
  orbits of C^7 fiducials padded to r≥7; Lovász-theta orthogonal
  representation of C7⊠² from a symmetry-reduced LP (θ=11.0069156990, rank 9;
  top-r eigenvectors used, message-dependent phases); embeddings of the best
  prior r=4,5,6,7,8 arrays (spectral factorisation into K rows, zero/inactive
  directions given small `eps=1e-2` seed weight) and the prior W11 r=8
  rank-one array.
- **Calibration range:** r=8 (primary), r=7 and r=6 with the same seed families.

## d=8 results (best per factor rank; full table in outputs/search_summary.json)

| r | K | field | residual_metric | Fo | min eig beta | best source |
|---:|---:|:---:|---:|---:|---:|---|
| 8 | 1 | complex | **3.148924e-04** | 2.810 | -8.0e-18 | Weyl clock-shift random fiducial |
| 8 | 1 | real | 1.113115e-03 | 2.511 | -1.3e-17 | random real frame |
| 8 | 2 | complex | 2.190535e-04 | 2.617 | -6.2e-18 | DFT random phase |
| 8 | 2 | real | 5.7626e-04 | 2.526 | -6.8e-18 | random real |
| 8 | 3 | complex | 1.3725e-04 | 2.501 | -3.8e-18 | DFT structured |
| 8 | 4 | complex | 6.647980e-05 | 5.410 | -1.9e-18 | prior r=4 embedding |
| 8 | 4 | real | 2.6588e-04 | 2.533 | -4.3e-18 | random real |
| 8 | 5 | complex | 4.7416e-05 | 4.447 | -2.0e-18 | prior r=5 embedding |
| 8 | 6 | complex | 4.7414e-05 | 4.447 | -1.7e-18 | prior r=5 embedding |
| 8 | 7 | complex | 4.7417e-05 | 4.447 | -1.2e-18 | prior r=5 embedding |
| 8 | 8 | complex | **2.840272e-05** | 2.517 | +2.05e-06 | random complex + Adam lr=2e-4 |
| 8 | 8 | real | 1.226782e-04 | 2.522 | +3.1e-10 | random real |

Other d=8 highlights: DFT r=8 K=8 complex `5.8317e-05`; DFT r=8 K=7
`5.8302e-05`; prior r=7 embedding K=8 `8.014e-05`; prior r=6 embedding K=8
`9.000e-05`; theta-phase seeds best `4.248e-04` (K=1/2/4) and `3.241e-04` (K=8).
Seed-family bests are recorded in `outputs/search_summary.json`.

## Independent verification (`outputs/verification_top.json`)

Verified with `scripts/c7sq.py` (unchanged copy of the prior campaign's
`common/c7sq.py`, `verify_ensemble`):

| candidate | r | K | residual_metric | sum_residual | min eig beta | min eig rho | feasible 1e-12 |
|---|---:|---:|---:|---:|---:|---:|:---:|
| `best_r8_K8_cplx_random_adam_cross_s1081` | 8 | 8 | 2.840272e-05 | 3.89e-16 | +2.05e-06 | +0.12492 | False |
| `best_r8_K8_cplx_prior_from5_eps0.01_s1280` | 8 | 8 | 4.741333e-05 | 7.22e-16 | +3.45e-18 | ~3.33e-05 | False |
| `best_r8_K8_cplx_dft_random_s1180` | 8 | 8 | 5.831718e-05 | 4.86e-16 | +2.02e-08 | — | False |
| `best_r8_K1_cplx_weyl_random_s401` | 8 | 1 | 3.148924e-04 | 3.61e-16 | -8.0e-18 | — | False |
| `best_r8_K1_cplx_dft_random_s301` | 8 | 1 | 3.653629e-04 | 5.00e-16 | -7.9e-18 | — | False |
| `best_r8_K4_cplx_prior_from4_eps0.01_s1640` | 8 | 4 | 6.647980e-05 | 9.99e-16 | -1.86e-18 | — | False |
| `best_r8_K8_real_random_s2008` | 8 | 8 | 1.226782e-04 | 6.11e-16 | +3.10e-10 | — | False |
| `best_r8_K1_real_random_s2001` | 8 | 1 | 1.113115e-03 | 5.00e-16 | -1.27e-17 | — | False |
| `best_r7_K7_cplx_prior_from5_eps0.01_s3304` | 7 | 7 | 4.741395e-05 | 8.88e-16 | +1.21e-18 | — | False |
| `best_r6_K6_cplx_prior_from5_eps0.01_s3703` | 6 | 6 | 4.741392e-05 | 5.55e-16 | +5.83e-18 | — | False |

Frame consistency checks (Q orthonormality, reconstructed rho/betas vs saved
arrays, trace=1) are recorded in the same JSON; all residual metrics are far
above the `<1e-12` numerical-witness threshold. No exact lift over Q(zeta7)
was attempted because no numerical survivor exists.

## Files

- Scripts (`scripts/`): `engine.py` (fast objectives, analytic gradients,
  RGD/Adam/IRLS, seed conversion helpers), `seeds.py` (random, DFT,
  Weyl–Heisenberg, Lovász-theta, prior embeddings), `search.py` (104-job
  multi-start worker driver), `polish.py` (Adam continuation driver; not run
  before wrap-up), `aggregate.py`, `verify_top.py`, `inventory.py`,
  `test_engine.py`, `c7sq.py` (unchanged prior common definitions).
- Outputs (`outputs/`): `search_summary.json` (all 104 records, best tables,
  saved candidate manifests), `verification_top.json`, `inventory.json`,
  `theta_c7sq_gram.npz` (symmetry-reduced theta Gram), `logs/main_w*.jsonl`
  (raw worker records), `raw_arrays/*.npz` (best Q,lam per job),
  `arrays/best_*.npz` + `.manifest.json` (full rho/betas/Q/lam candidates).
- Key arrays:
  - `outputs/arrays/best_r8_K8_cplx_random_adam_cross_s1081.npz`
    (best d=8: residual 2.840272e-05)
  - `outputs/arrays/best_r8_K1_cplx_weyl_random_s401.npz`
    (best rank-one d=8: 3.148924e-04)
  - `outputs/arrays/best_r8_K8_real_random_s2008.npz` (best real: 1.226782e-04)
  - `outputs/arrays/best_r8_K8_cplx_prior_from5_eps0.01_s1280.npz`
    (prior r=5 embedding: 4.741333e-05)

## Honesty / limitations

- All results are numerical, non-convex local-search near-candidates; zero
  claims of m=11 feasibility or exact certificates.
- No `povm_code` manifest was written (`residual_metric` ~1e-5..1e-3 >> 1e-12).
- `alpha*(C7⊠²) ∈ {10,11}` is unchanged.
