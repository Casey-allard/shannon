# qd-p2-w12 — d=11 local-dimension projective / block-frame search (Pod 2, m=11)

**Agent:** `qd-p2-w12`  **Pod:** `pod2_quantum_lower`  
**Assignment:** d=11 local-dimension projective and block-frame search  
**Status:** numerical negative evidence; **no m=11 zero-error ensemble**, **no residual < 1e-12**, no exact Q(zeta7) lift attempted/claimed.

## Headline verdict

- **134 bounded runs** (analytic-gradient Adam, exact-sum block-frame parameterisation at Schmidt rank r=11) over projective frames (K=1) and factor ranks s=K=2..11 (K=11 complete for general PSD beta at r=11).
- **Best Fo objective:** `Fo = 1.042662e-01` at tag `C_K1_w01_cont` (K=1, init `warm:K1_Fo_w01frame`), with independently re-verified `residual_metric = 9.178597e-04` (`cross_product_fro_max = 9.178597e-04`, `sum_residual = 2.84e-16`, min eig beta = `-3.32e-17`).
- **Best residual metric overall:** `1.1416127545e-05` at tag `F2_K11_haar` (K=11, F2 objective). This is the maximally-mixed / depolarised point `beta_i^u = (1/539) I_11` (Fo = `1.836735`); it is the **analytic floor of the direct squared-Frobenius F2 objective**, NOT a code or a step toward feasibility. Analytic value `sqrt(11)/(49*11)^2 = 1.1416127544e-05`; min eig beta `1.855284e-03`.
- **Best residual among Fo-objective runs:** `9.152690e-04` (`C_K4_liftK1_eps0p01`, Fo=`1.042668e-01`).
- **No candidate passes `feasible_numeric_1e-12`**; the smallest verified residual is ~`1.14e-5` (a non-feasible uniform artefact), 7 orders of magnitude above 1e-12. The bracket `10 <= alpha*(C7⊠²) <= 11` is unchanged.
- **Higher factor rank K=2..11 did not lower Fo beyond the K=1 (projective-frame) basin:** fresh random/DFT/clock/theta starts at K>=2 plateau at Fo ~0.21–0.24; classical-m10 warm starts reach ~0.114; lifting the best K=1 candidate to K=2..11 relaxes back to the same K=1 value and does not improve it.

## Exact formulation and optimiser

General PSD beta ensemble at Schmidt rank r=11: `beta_i^u >= 0`, `sum_u beta_i^u = rho` (Tr rho=1), `beta_i^u beta_j^v = 0` for `i!=j`, `u~v` (including `u=v`, closed-neighbourhood mask `M`, 49*9=441 ones). Block-frame parameterisation:

```
Q_i in C^{(49 K) x 11}, Q_i^* Q_i = I_11, theta in R^11, lam = sqrt(softmax(theta))
W_i = Q_i diag(lam),   beta_i^u = (W_i^u)^* W_i^u,   rho = diag(lam^2), Tr rho=1
Fo = 2 sum_{i<j} || M_K o (W_i W_j^*) ||_F^2 = 2 sum_{i<j} sum_{u~v} Tr(beta_i^u beta_j^v)
F2 = sum_{i<j} sum_{u~v} || beta_i^u beta_j^v ||_F^2
```

- K=1 is the rank-one-per-site projective-frame ansatz W_i (49x11 complex); K=s is per-site factor rank s; K=11 is complete for general PSD beta at r=11.
- Analytic gradients for Fo and F2 on the Stiefel product were checked by finite differences (relative error 1e-9–1e-11 at K=1,2,3), dense/formula equivalence to 1.3e-15, and residual tools against `common/c7sq.verify_ensemble` (`engine_validation.json`). Optimiser: Adam with polar retraction and exponential/cosine learning-rate decay; bounded stages 350–800 steps (plus 1500-step K=1 continuations).

## Initialisations tested

- complex and real Haar Stiefel frames (random); DFT-submatrix frames (49-point DFT columns, random phases); Z7^2 clock-shift character phases on random frames; basis-orthogonal one-hot packing;
- Lovász-theta orthogonal representation: solved C7 theta SDP value `3.317667232` (analytic `3.317667207`), rank `3`, tensor-product 49 vectors in C^9, padded to C^11 with Z7^2 clock phases (`theta_seed_vectors.npz`; max confusable-distinct overlap `1.59e-11`);
- classical maximum independent-set m=10 warm frames (random / DFT / duplicate 11th message) for K=1..11;
- prior read-only near-candidates: W01 r11 frame, W07 r11 frame, W07 PSD s=2, W08 improved s=2, and best prior rho/beta arrays at r=2..10 padded to r=11 and embedded at K (and K=1 rank-one truncations).

## Results

### Best Fo per factor rank K (all inits, Fo objective)

| K | best Fo | tag | residual_metric | fresh-start Fo (excl. warm/lift/prior/frame) |
|---:|---:|---|---:|---:|
| 1 | 1.042662e-01 | `C_K1_w01_cont` | 9.1786e-04 | 1.099705e-01 |
| 2 | 1.042664e-01 | `C_K2_liftK1_eps0p01` | 9.1788e-04 | 1.119218e-01 |
| 3 | 1.042667e-01 | `C_K3_liftK1_eps0p01` | 9.1551e-04 | 1.119410e-01 |
| 4 | 1.042668e-01 | `C_K4_liftK1_eps0p01` | 9.1527e-04 | 2.149828e-01 |
| 5 | 1.139485e-01 | `K5_Fo_m10_random_x1500` | 2.0920e-03 | 1.139485e-01 |
| 6 | 1.042677e-01 | `C_K6_liftK1_eps0p01` | 9.1757e-04 | 1.139426e-01 |
| 7 | 2.242043e-01 | `K7_Fo_haar_s0` | 2.4032e-03 | 2.242043e-01 |
| 8 | 1.042699e-01 | `C_K8_liftK1_eps0p01` | 9.2605e-04 | 2.131739e-01 |
| 9 | 2.225392e-01 | `K9_Fo_haar_s0` | 4.5535e-03 | 2.225392e-01 |
| 10 | 2.217584e-01 | `K10_Fo_real_s0` | 4.1826e-03 | 2.217584e-01 |
| 11 | 1.042749e-01 | `C_K11_liftK1_eps0p01` | 9.3608e-04 | 1.120699e-01 |

### K=1 (projective frame) by initialisation family (best per family)

| family | best Fo | tag | residual_metric |
|---|---:|---|---:|
| warm:K1_Fo_w01frame | 1.042662e-01 | `C_K1_w01_cont` | 9.1786e-04 |
| w01frame | 1.042701e-01 | `K1_Fo_w01frame` | 9.3199e-04 |
| w07frame | 1.060662e-01 | `K1_Fo_w07frame` | 1.7818e-03 |
| m10_dft | 1.099705e-01 | `K1_Fo_m10dft_s1` | 1.1714e-03 |
| m10_random | 1.119090e-01 | `K1_Fo_m10r_s2` | 2.0358e-03 |
| prior_embed | 1.183148e-01 | `K1_Fo_prior_r8` | 1.7873e-03 |
| m10_dup | 1.996370e-01 | `K1_Fo_m10dup_s0` | 9.9637e-03 |
| real | 2.231772e-01 | `K1_Fo_real_s1` | 3.4775e-03 |
| clock | 2.242321e-01 | `K1_Fo_clock_s1` | 2.9438e-03 |
| haar | 2.300055e-01 | `K1_Fo_haar_s1` | 2.7011e-03 |
| dft | 2.314523e-01 | `K1_Fo_dft_s2` | 3.3681e-03 |
| theta | 2.871068e-01 | `K1_Fo_theta_s0` | 4.0617e-03 |
| basis_orth | 3.636364e-01 | `K1_Fo_basis_s1` | 8.2634e-03 |

### Direct F2 descent and the uniform-floor artefact

The F2 objective is minimised at the depolarised (maximally mixed) block-frame point `beta_i^u = (1/(49 r)) I_r`; at r=11 this gives analytically `Fo = 1.8367346939`, `F2 = 3.1611048666e-6`, `residual_metric = 1.1416127544e-5`. Both complex and real F2 runs at K=1,2,5,11 converge to this floor as K increases (K=11 reaches it to ~1e-15), confirming the low residual is an eigenvalue-balancing artefact, not feasibility. The uniform point has nonzero cross products.

| K | F2 complex res | F2 real res | F2 (complex) | uniform-floor res |
|---:|---:|---:|---:|---:|
| 1 | 4.3426e-04 | 5.2599e-04 | 1.1074e-04 | nan |
| 2 | 1.5906e-04 | 1.6412e-04 | 5.0969e-05 | 1.4725e-04 |
| 5 | 4.2486e-05 | 4.1252e-05 | 1.0992e-05 | 3.7252e-05 |
| 11 | 1.1416e-05 | 1.1416e-05 | 3.1611e-06 | 1.1416e-05 |


### Real vs complex and warm starts

- K=1 Haar: best complex Fo `2.300e-1`, best real Fo `2.232e-1` (same basin; no complex advantage observed). F2: complex and real both flow to the same uniform floor.
- Classical m=10 warm starts are the best fresh basins: K=1 DFT-warm best Fo `1.0997e-1` (res `1.171e-3`); K=2..11 m10 warms reach Fo `1.119e-1`–`1.140e-1` (K=11: `1.121e-1`, res `1.954e-3`). Lifting the W01-frame K=1 optimum to K=2..11 yields Fo `1.0427e-1` but the same K=1 ensemble (new factor blocks relax to no improvement).
- Theta seed (padded Lovász representation) starts with edge cross residual zero and only diagonal cross residual nonzero; after 800 Adam steps best K=1 Fo `2.871e-1` (res `4.06e-3`).
- Prior-embedding at K=1: best padded prior is r=8 (`Fo=1.183e-1`, res `1.787e-3`); r=6,7 also descend to `1.46e-1`, `1.33e-1`. Prior W01 r11 frame continuation gives the best Fo overall `0.104266159` (slightly below W01's stored 0.104420 and W07's 0.106244).

## Best candidates (independent re-verification)

| file | K | Fo | F2 | cross_product_fro_max | sum_residual | min eig rho | min eig beta | feasible 1e-12 |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `outputs/arrays/best_Fo.npz` | 1 | 1.042662e-01 | 4.3554e-04 | 9.1786e-04 | 2.84e-16 | 5.2133e-02 | -3.32e-17 | False |
| `outputs/arrays/best_residual.npz` | 11 | 1.836735e+00 | 3.1611e-06 | 1.1416e-05 | 2.08e-16 | 9.0909e-02 | 1.86e-03 | False |
| `outputs/arrays/best_Fo_K11_lift.npz` | 11 | 1.042749e-01 | 4.3198e-04 | 9.3608e-04 | 2.50e-16 | 5.2138e-02 | -6.94e-18 | False |
| `outputs/arrays/best_Fo_K11_fresh.npz` | 11 | 1.121230e-01 | 5.2584e-04 | 1.9543e-03 | 4.86e-16 | 4.6147e-04 | -3.92e-17 | False |

Q orthonormality errors are 5.6e-15–5.6e-15; saved betas match reconstructed betas to 0. `rho` trace 1.

## Honest interpretation and limitations

- All results are **numerical negative evidence** from finite bounded nonconvex searches; no exclusion proof is claimed. A nonzero Fo/F2 local minimum does not prove m=11 infeasible at d=11, nor at higher rank.
- The reported best residue `1.14e-5` is the uniform-point artefact of the Frobenius residual; the structurally meaningful trace objective Fo stays at >= `0.10427` (far from 0). No candidate approaches `< 1e-12`; no cyclotomic/algebraic lift was possible or claimed.
- Higher factor rank s=K=11 is exact for general PSD beta at Schmidt rank 11, so these searches cover all general PSD ensembles at r=11 up to local optimisation limits; random multi-start may miss narrow basins.
- The bracket `10 <= alpha*(C7⊠²) <= 11` is unchanged. `alpha*(C7⊠²)=11` is not established; this work neither constructs an exact ensemble nor proves infeasibility.
- Real vs complex: same quality of minima; complex did not improve the best Fo or residual floor.

## Files

- Scripts: `scripts/d11lib.py` (engine), `scripts/run_search.py`, `scripts/batch_runner.py`, `scripts/plans_batchAB.json`, `scripts/plans_batchC.json`, `scripts/gen_theta_seed.py`, `scripts/betapolish.py`, `scripts/pilot_landscape.py`, `scripts/validate_engine.py`, `scripts/scan_prior.py`, `scripts/uniform_floor.py`, `scripts/aggregate.py`, `scripts/verify_top.py`, `scripts/build_report.py`.
- Outputs: `outputs/logs/records/*.json` (one per run), `outputs/logs/*.log`, `outputs/arrays/*.npz` (Q, theta, lam, rho, betas), `outputs/arrays/best_Fo.npz`, `outputs/arrays/best_residual.npz`, `outputs/arrays/best_Fo_K11_lift.npz`, `outputs/arrays/best_Fo_K11_fresh.npz`.
- Summaries: `outputs/summaries/search_summary.json`, `verify_top.json`, `uniform_floor.json`, `theta_seed_meta.json`, `engine_validation.json`, `prior_scan.json`.
- Logs: `outputs/logs/batchAB_runner.log`, `outputs/logs/batchC_runner.log`, `outputs/logs/verify_top.log`.
