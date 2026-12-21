# qd-p2-w19 — Round-2 bounded m=11 code search + K_V evaluation / GNS test

**Agent:** `qd-p2-w19` · **Pod:** `pod2_vq_model_cert` · **Task:** `task-42`
(tree `tree-a7e8c2de89848c9d`) · **Status:** `numerical diagnostic only`.

**Headline:** no genuine m=11 POVM code, no `<1e-12` residual, no rational
Farkas certificate and no exact claim. Best polished Round-1 candidate improved
from `1.638784746466563e-06` to **`1.2666899315303888e-06`** at r=49
(PSD-beta projected-gradient polish, 3 bounded steps). All residuals remain
~6 orders of magnitude above `1e-12`; `alpha*(C7⊠²) ∈ {10,11}` unchanged.

> **Correction (2026-12-21, round-2 wrap-up):** the `p = 1.6974e-4`
> SCS point `scs_vq_x` came from Pod-1's **pre-fix sign-inverted export**
> (`A_vq = +R`, which enforced `K_V ⪯ 0` instead of `K_V ⪰ 0`). The
> "~120× p suppression" and any inference that the valid `K_V ⪰ 0` model
> forces `p → 0` are **WITHDRAWN**. Pod-1 re-exported the corrected model at
> 11:22/11:23 (`VQ tail A = -R`, rowmajor sha `51caee1a…b199b2ad`); the
> independent corrected-model SCS point has **`p ≈ 0.020408 ≈ 1/49`**, not
> `1.7e-4`. Fixed-point `K_V` evaluations at the saved x vectors (e.g.
> `R x` min eig `-0.042622` at `scs_probe_x` and `-2.1265e-6` at the pre-fix
> `scs_vq_x`) remain numerically valid as evaluations of the `K_V` blocks at
> those points, but the pre-fix SCS `p` values are withdrawn as model
> diagnostics. The improved PSD polish `1.266689932e-6` is independent of
> this correction.

## 1. K_V block evaluation on Pod-1 pseudo-moment points

Loaded Pod-1's read-only `model/VQ_blocks_rowmajor.npz` (`R0..R9`, sha256
`b05bd57f3080333dadd05a657e28b476041757a0de8b4e8df78b5343640dd315`) and
`VQ_blocks_meta.json` (sha256 `af48cbb871ece9285d9479137e18f72ad03088f8a422d86aa1bf360674d06fa1`).
For each block `k`, `s_k = R_k x` is inverted as a row-major √2-realified
symmetric svec of size `nreal`, then `eigvalsh` computes its minimum
eigenvalue. Independent reproduction of the K_V validity diagnostic:

| point | p = x[0] | union min eig of 10 VQ blocks |
|---|---:|---:|
| `scs_probe_x` (full via `reduction_map.npz`, old K-lift SCS) | 0.020405447160986193 | **−0.042622297525739636** (matches Pod-1 `vq_blocks_at_scs.json` exactly to 15 digits) |
| `scs_aug_x` (old augmented SCS point) | 0.020407797316860394 | −0.023989591884809966 |
| `scs_vq_x` (**pre-fix sign-inverted export**, `A_vq=+R`; its p withdrawn) | 0.00016973879645575465 (withdrawn) | −2.1264925190153423e−06 (only `VQ:A1_triv` negative; other 9 blocks ≥ −1.7e−14) |

**Conclusion (corrected, honest):** no available saved SCS point is exactly
K_V-feasible; at the fixed points the minimum `VQ` block eigenvalue is
−0.042622 (`scs_probe_x`), −0.023990 (`scs_aug_x`) and −2.1265e−6 at the
pre-fix `scs_vq_x`. The pre-fix `scs_vq_x` `p = 1.6974e-4` is **withdrawn**:
that export had the wrong sign (`K_V ⪯ 0`). Under the corrected export
(`A=-R`, rowmajor sha `51caee1a…b199b2ad`) Pod-1's independent corrected-model
SCS gives `p ≈ 0.020408 ≈ 1/49`. Therefore these bounded diagnostics do
**not** show that valid `K_V ⪰ 0` forces `p → 0` or `τ → 0`; that question
remains open and requires Pod-1's high-precision primal/Farkas certificate.

Per-block minimum eigenvalues on the three points are in
`outputs/vq_eval_gns.json` (`vq_block_eval`).

## 2. GNS extraction from the near-K_V-feasible pseudo-moment `scs_vq_x`

Using the old 392 dimensions of the **pre-fix sign-inverted** SCS point
`scs_vq_x` in `npa2_sdp.build_full_M2` / `build_full_L` (M2 min eig
−1.276752885e−05 matches Pod-1's reported `min_psd_eig`), extracted
multiplication operators `G_(i,u)` for ranks r = 11,16,25,36 (and control
`scs_aug_x` r=36). This extraction is a diagnostic for that pre-fix SCS point
only and is **not** evidence about the corrected `K_V ⪰ 0` model:

| source | r | min eig G | min eig rho | official residual_metric |
|---|---:|---:|---:|---:|
| `scs_vq_x` | 11 | −4.11e−05 | −0.2530 | 5.843e−04 |
| `scs_vq_x` | 16 | −4.34e−05 | −0.2909 | 8.521e−04 |
| `scs_vq_x` | 25 | −4.35e−05 | −0.1862 | 3.481e−04 |
| `scs_vq_x` | 36 | −4.36e−05 | −0.1274 | 1.618e−04 |
| `scs_aug_x` | 36 | −1.25e−04 | −1.5066e−04 | 1.916e−05 |

**No extraction is a valid PSD ensemble or code** (min eig rho strongly
negative for the K_V-near-feasible point, residual ≥1.6e−4); the attempted
pseudo-moment→code GNS route fails. Saved arrays:
`arrays/gns_scs_vq_x_r{11,16,25,36,49}.npz`,
`arrays/gns_scs_aug_x_r{11,16,25,36,49}.npz` (diagnostic arrays only; rejected
as codes).

## 3. Bounded targeted code search

### (A) Direct PSD-beta projected-gradient polish of Round-1 near-candidates

Projected normalized-gradient descent on the exact squared-Frobenius objective
`F2 = Σ_{i<j,u~v} ||beta_i^u beta_j^v||_F^2` with retraction to
`beta_i^u⪰0`, equal message sums, trace 1. All arrays audited with
`PRIOR/common/c7sq.verify_ensemble`.

| candidate | r | source residual | polished residual | sum_res | min eig rho | min eig beta | steps |
|---|---:|---:|---:|---:|---:|---:|---:|
| **w02 d7 r49** | 49 | 1.638785e−06 | **1.266690e−06** | 1.73e−17 | +0.01696 | +2.79e−04 | 3 |
| w02 d6 r36 | 36 | 2.277418e−06 | 1.936731e−06 | 2.08e−17 | +0.02696 | +5.14e−04 | 5 |
| w02 d5 r25 | 25 | 3.933557e−06 | 3.340674e−06 | 3.47e−17 | +0.03994 | +7.82e−04 | 8 |

All polished arrays are strictly PSD ensembles, all far from `<1e-12`.
Saved: `arrays/psdpolish_w02_d7_r49.npz`,
`arrays/psdpolish_w02_d6_r36.npz`, `arrays/psdpolish_w02_d5_r25.npz`.

### (B) Phase-space / projective seeds (K=1 block-frame F2 Adam, 25 steps)

Heisenberg-Weyl displacement frames `D_(a,b)=X_r^a Z_r^b` on r=7..11
(random and basis seed vectors `g_i`) and projective Fourier-character frames
with random automorphisms/phases; plus truncated saved Round-1 qd-p2-w19
arrays. Best of these new seeds: `weyl_r11_random` residual 4.3226e−04;
`projective_r9` 5.6885e−04; `weyl_r7_random` 4.4551e−04; `weyl_r7_basis`
4.2324e−04; basis seeds at r≥9 hit a degenerate 1.4284e−01 residual (unused
coordinates). None approaches the prior near-candidates. Saved as
`arrays/targeted_*.npz` (20 arrays).

`outputs/targeted_search.json` summarizes both arms: best residual
`1.2666899315303888e-06`, `n_feasible_1e-12 = 0`.

## 4. Honest outcome / limitations

- **No m=11 code, no POVM manifest, no `<1e-12` survivor, no exact
  `Q(ζ7)` lift, no rational Farkas certificate.** All numbers are float64
  numerical diagnostics (SCS points used here are Pod-1's read-only
  inaccurate diagnostics).
- `K_V` itself was not rebuilt from scratch in this seat; the Round-1
  reference min eig −0.042622297525739636 was reproduced to 15 digits by
  evaluating Pod-1's exported `R0..R9` blocks from the snapshot available at
  run time (sha `b05bd57f…dd315`). Pod-1's corrected re-export (`A=-R`,
  rowmajor sha `51caee1a…b199b2ad`) is noted in the correction above; the
  fixed-point `R x` evaluations remain valid as block evaluations at those
  saved x vectors, while the pre-fix SCS `p` values are withdrawn.
- **Withdrawn:** the pre-fix `p = 1.6974e-4` vs `0.0204` comparison, the
  "~120× suppression" statement, and any claim that the valid `K_V ⪰ 0` model
  numerically forces `p → 0` / near-infeasibility. That point came from the
  sign-inverted export (`K_V ⪯ 0`). Corrected-model SCS (Pod-1/Pod-2 lead)
  gives `p ≈ 0.020408 ≈ 1/49`. What remains valid are the fixed-point `R x`
  minimum-eigenvalue evaluations above and the independent PSD polish result
  `1.266689932e-6`. Whether valid `K_V ⪰ 0` makes m=11 infeasible is open;
  high-precision primal/Farkas remains with Pod-1/Pod-5/Pod-6.
- GNS from `scs_vq_x` gives non-PSD rho/G because the SCS point is inaccurate
  (M2 min eig −1.28e−5); not a valid candidate.

## Files
- `scripts/vq_eval_gns.py` — K_V block evaluation + GNS extraction (read-only
  inputs from Pod-1 Round-1/Round-2 model).
- `scripts/targeted_search.py` — bounded PSD projected-gradient polish +
  Weyl/projective K=1 F2-Adam seed search.
- `outputs/vq_eval_gns.json`, `outputs/targeted_search.json`.
- `arrays/*.npz` (30 files: 3 polished PSD arrays, 20 targeted seeds, 10 GNS
  diagnostic arrays; explicit `rho`,`betas` saved for polished/GNS and
  targeted files).
- `logs/vq_eval_gns.log`, `logs/targeted_search.log`.
