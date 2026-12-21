# qd-p2-w23 — Round-2 perturbation / cutting-plane analysis from the K_V negative direction

**Pod 2 VQ-model validation (task-42), Round 2. All results float diagnostics only; no exact certificate, no `<1e-12`/feasibility overclaim.**

## 0. Critical sign finding in the initial canonical export (fixed)

The first canonical round-2 export had the 10 VQ PSD blocks (rows 19496..33047)
stored as `A_VQ = +R` instead of the documented `A = -R` (`R x = svec(K_V(x))`):
`Apsd[19496:19496+3570] == +R0` (maxdiff 0 vs `-R0@T` ~2172), so a standard
conic consumer `A x + s = b, s>=0` would have imposed `-K_V(x) >= 0` (slack
`b-Ax = -R x`, min eig `-2.6737 = -max eig` of the actual block). Old 22 blocks
were correct (`b-Ax` gave the known round-1 PSD eigs, e.g. `old:A1_triv
-4.1359e-5`). I reported this to `qd-pod2`/`qd-pod1`; **Pod1 corrected the
export** (verified on-disk hashes below) and the round-1 `scs_vq_probe p=1.70e-4`
was withdrawn. `outputs/model_sign_audit.json` records the checks.
K_V itself is valid; this was an export/sign bug.

Corrected hashes verified here:
`VQ_full_Apsd_rowmajor.npz` = `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`,
`VQ_red4208_Apsd_rowmajor.npz` = `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`,
`VQ_blocks_rowmajor.npz` = `b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315`.
After the fix, `b - A x` for the VQ `VQ:A1_triv` block at the round-1 SCS point
gives min eig `-0.0426222975257398`, equal to the direct `R0@x` block and the
full 1080×1080 `K_V` min eig `-0.0426222974772935`.

## 1. Full 1080×1080 K_0 / K_V spectrum at the round-1 SCS candidate

`scripts/full_kv_spectrum.py` rebuilds the full-space K-lift from the round-1
SCS `scs_probe_x.npz` (`x_full = T_round1 @ x_red`, `p = 0.020405447160986193`)
using the prior w06 `clique_localizers` (read-only), and eigendecomposes both
1080×1080 Hermitian Gram matrices. Saved in
`outputs/arrays/full_KV_K0_spectrum.npz`, `outputs/full_kv_spectrum.json`.

- `K_0`: min eig `-1.217864620504799e-17`, max eig `1.449895171987441`;
  **no negative eigenvalue below -1e-6** (numerically PSD).
- `K_V`: min eig **`-0.04262229747729354`**, max eig `2.6737433987330452`;
  **14 negative eigenvalues below -1e-6** (6 below -1e-3), Hermiticity error 0.
  Smallest: `-0.0426222975, -0.0144517529, -0.0092400437, -0.0087201989,
  -0.0011953468 (×2), -0.0009780979, -0.0008944187, -0.0006521920 (×2),
  -0.0002183711 (×2), -0.0002152971, -4.4161020e-5`.
  All violated curvature is in K_V; K_0 alone does not see it.

## 2. Negative eigenvectors expressed as valid linear cuts in x

`scripts/cuts_from_kv.py` diagonalizes the 10 reduced realified VQ blocks
(84,40,24,12,48,24,48,24,96,48; each complex mode appears doubled in the
realification) at `x_SCS`. For a unit realified eigenvector `u` of block `k`
with `svec(B_k(x)) = R_k x`:
`u^T B_k(x) u = w(u)^T R_k x = c_k^T x`, `c_k = R_k^T w(u)`,
with `w_diag = u_i^2`, `w_off = sqrt(2) u_i u_j`.
Since `K_V(x) >= 0` implies `B_k(x) >= 0`, the inequality **`c_k^T x >= 0`
is valid** and is violated at `x_SCS` by `-lambda`.

Top 4 distinct modes (each duplicated as a ±/realified pair; saved 8 cuts in
`outputs/arrays/kv_cuts.npz`, `c_full` 4957-dim and `c_z = T^T c_full`
4208-dim; details in `outputs/kv_cuts.json`):

| block | λ at round-1 SCS | ‖c‖₂ | normalized cut λ/‖c‖ | c[0] (p coeff) | ‖c‖ old / X / E / T |
|---|---:|---:|---:|---:|---|
| VQ:A1_triv | -0.04262229753 | 327.79 | -1.3003e-04 | 0 | 129.9 / 23.1 / 175.2 / 243.6 |
| VQ:A1_triv | -0.01445175086 | 1355.69 | -1.0660e-05 | 0 | 1345.9 / 16.6 / 46.9 / 154.6 |
| VQ:A2_triv | -0.00924004353 | 336.65 | -2.7447e-05 | 0 | 0 / 8.7 / 255.7 / 218.8 |
| VQ:A1_triv | -0.00872019976 | 914.92 | -9.5311e-06 | 0 | 900.9 / 14.8 / 39.7 / 153.6 |

`c_k^T x_SCS = λ` checked to ≤`2.8e-16`; `c_k^T (T z_ls)` matches
`c_k^T x` to ≤`2.6e-16` (`outputs/kv_cuts.json`). Further negative modes
include A1_triv/A2_triv/B1_triv/B2_triv/E_triv (14 full negative eigenvalues).

**Cut-off / corrected-point test** (`outputs/kv_cuts_evaluated.json`):
- At round-1 SCS `x_full`: all 8 cuts negative, top `-0.0426223`, so adding
  even the single top cut cuts off the current point (margin `0.0426`).
- At the lead's sign-corrected SCS near-feasible point
  (`runs/round2/pod2_vq_model_cert/agents/qd-pod2/outputs/lead_scs_corrected_x.npz`,
  `p=0.020408282198`, old min eig `-1.18e-4`, VQ worst `-1.06e-6`):
  **all 8 cuts are positive** (`+0.034294` top; ranges `0.0152..0.0343`).
  Thus the cuts cut off the round-1 point but the corrected point can still
  satisfy the original constraints + K_V numerically (and all these cuts).
- At `z_ls` (round-1 x projected onto the 749 canonical equalities via
  `x=Tz`, `p=0.020405447`): cuts are negative (e.g. `-0.0478, -0.0702`),
  as expected for this non-PSD projection.

## 3. Bounded min-residual search on reduced pseudo-moment variables

`scripts/minres_search.py`: variables `z in R^4208`, `x=T z` (749 equalities
exact), all 32 corrected PSD blocks (`svec(B_k)=b_psd_k-(Apsd_red z)_k`),
44 inequalities. Minimized
`J(z)=Σ_k Σ_{λ_i(B_k(z))<0} λ_i^2 + 100 Σ_r max((Aineq z-b_ineq)_r,0)^2
+ w_p (p(z)-p0)^2` (p penalty only in pinned runs) with analytic gradient
`G_M=2Σ_{λ<0} λ v v^T`, `grad_z = -Apsd_red^T w_svec(G_M)`; gradient checked
against FD at `z_ls`: rel err `1.52e-5` (nonsmooth eigenvalue kink). SciPy
L-BFGS-B, bounded 80 iterations per run (~19–26 s each), 4 runs:
two starts: `z_ls` and `z_lead` (lead corrected x projected to canonical
equalities, `p=0.020408282`, `J=9.8438e-8`, old min `-1.18399e-4`, VQ min
`-1.05749e-6`, ineq viol `5.83e-6`). Results in
`outputs/minres_results.json`, arrays `outputs/arrays/minres_*.npz`.

| run | p_final | J_final | F_psd_old | F_psd_VQ | min eig old22 | min eig VQ10 | #cuts violated |
|---|---:|---:|---:|---:|---:|---:|---:|
| initial z_ls | 0.020405447 | 8.850e-02 | 8.850e-02 | ~0 | -1.581e-02 | -1.833e-01 | 6/8 |
| initial z_lead | 0.020408282 | 9.844e-08 | 9.504e-08 | ~0 | -1.184e-04 | -1.057e-06 | 0/8 |
| leadstart_free_p | 0.020404777 | **3.042e-08** | 3.038e-08 | 1.6e-19 | **-8.351e-05** | **-2.692e-10** | 0/8 |
| leadstart_pinned_cap | 0.020408164 | 3.091e-08 | 3.088e-08 | 1.6e-19 | -8.313e-05 | -2.706e-10 | 0/8 |
| zls_free_p | 0.020400073 | 2.619e-07 | 2.364e-07 | 9.4e-18 | -1.789e-04 | -1.614e-09 | 0/8 |
| zls_pinned_scs | 0.020405371 | 1.910e-07 | 1.736e-07 | 9.5e-18 | -1.372e-04 | -1.620e-09 | 0/8 |

Observations:
- In every run **p stays ≈0.0204 (≈1/49 cap), NOT driven to 0**. K_V PSD
  violation is driven from `-0.183`/`-1.06e-6` down to `~1e-10..1e-9`; all
  8 linear cuts are satisfied at the final points (`+0.015..+0.045`).
- The residual floor is dominated by old-block PSD violations of order
  `~1e-4` (`old:E_triv` worst, then `old:A1_triv/B2_triv/B1_triv`), the same
  order as the lead corrected SCS run (`min old eig -1.18e-4`). No exact
  feasible point or certificate was obtained; this is numerical evidence that
  the valid-K_V strengthened model remains near-feasible at m=11 rather than
  forcing p/tau→0.
- Consistent with lead's corrected SCS (pd≈0.020408282, VQ worst `-1.06e-6`,
  old worst `-1.18e-4`): adding the K_V PSD constraint is not numerically
  infeasible at p=1/49; the earlier opposite impression came from the sign-
  inverted VQ export.

## 4. Scripts / outputs / files

- `scripts/vqlib.py` — model loader, svec<->matrix, block evaluation, cuts.
- `scripts/full_kv_spectrum.py` — full 1080×1080 K_0/K_V spectra/eigenvectors.
- `scripts/cuts_from_kv.py` — negative eigenvectors -> valid cuts in x/z.
- `scripts/minres_search.py` — bounded min-residual L-BFGS-B search.
- `outputs/full_kv_spectrum.json`, `outputs/kv_cuts.json`,
  `outputs/kv_cuts_evaluated.json`, `outputs/minres_results.json`,
  `outputs/model_sign_audit.json`.
- `outputs/logs/{full_kv_spectrum,cuts_from_kv,minres_search}.log`.
- `outputs/arrays/full_KV_K0_spectrum.npz` (full K_V, K_0 and small eigvecs),
  `outputs/arrays/kv_cuts.npz`, `outputs/arrays/minres_{leadstart_free_p,
  leadstart_pinned_cap,zls_free_p,zls_pinned_scs}.npz` (z and x final).

## 5. Honesty / scope

No exact feasibility, no rational Farkas dual, no certificate; all residuals
are float64 diagnostics. The sign-inversion finding concerns the initial
canonical export only and was fixed by Pod1 (verified hashes above). All
writes are under `runs/round2/pod2_vq_model_cert/agents/qd-p2-w23/`; the
corrected model and `qd-pod2`/`qd-pod1` outputs were read-only.
