# W06 Round 2 (R2-6/task-33) — GNS rank-16/25/36 near-candidates: reconstruction + polishing

Agent `lq-p4l-w06`, Pod 4 lower (`pod4_lower`), tree `tree-cf3b9aaf4be9b9c1`.
All writes confined to `runs/round2/pod4_lower_round2/agents/lq-p4l-w06/`.
Round-1/upper-W08 inputs were read-only. CPU only; every Python invocation
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline

- **Reconstructed** upper-W08's GNS multiplication-operator extraction exactly
  for `d=4,5,6` (`r=d²=16,25,36`) from the degree-3 SCS `m=11,p=0.0005`
  pseudo-moment, into my own code/arrays. Formula reproduced from W08
  `falsifier.py`: `G_a = diag(1/√λ) E[newidx]^T (L0 E)[newidx] diag(1/√λ)`.
  Normalization `rho=H0/TrH0`, `betas[i,u]=G_(i,u)/TrH0`; orientation confirmed
  against `common/c7sq.py::verify_ensemble` (verify cross residual equals
  `TrH0^{-2}` × raw W08 residual; sum residual ~1e-16):
  - d=4 (r=16): min eig G +1.632e-6, H0 min eig +7.996e-5, TrH0=0.462238,
    raw confusable-pair Frobenius residual 4.8946e-6 → normalized
    `2.29078e-5` (verify_ensemble `cross_product_fro_max=2.29078e-5`).
  - d=5 (r=25): normalized cross `1.6732e-5`; d=6 (r=36): `8.6044e-6`.
  - Note: the lead additionally reconstructed the mathematically correct
    conjugation variant `E[newidx]^T L0 E[newidx]` (normalized residual
    3.26358e-5, stored under lead outputs). This seat independently
    reconstructed, verified, and polished the **upper-W08 formula variant**
    (the one in W08 `falsifier.py`), and records that scope honestly here.

- **Polished** the r=16,25,36 general PSD beta ensembles with a rho-free
  projected gradient (PSD + equal-sum + PSD trace-1 rho alternating
  projections; line search on the quartic cross objective). All results remain
  **near-candidates, not exact witnesses** (`residual_metric >> 1e-12`):

| d | r=d² | GNS normalized cross (before) | polished cross (fresh `verify_ensemble`) | improvement | F objective | min eig beta | sum residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 2.2908e-5 | **7.1692e-6** | 3.20× | 1.2466e-6 | +2.45e-15 | 6.94e-17 |
| 5 | 25 | 1.6732e-5 | **4.0337e-6** | 4.15× | 3.9465e-7 | +3.16e-19 | 2.78e-17 |
| 6 | 36 | 8.6044e-6 | **2.5093e-6** | 3.43× | 1.5273e-7 | -8.19e-19 | 2.78e-17 |

  Fresh `common.verify_ensemble` on saved polished arrays confirms the table
  (see `outputs/verify_polished.json`, `outputs/SUMMARY_R2.json`); rho trace=1,
  rho PSD, Hermiticity errors ~1e-17. No `feasible_numeric_1e-12`; no
  `povm_code` manifest created; **no m=11 witness**.

## Exact definitions and orientation

Shared common (read-only) `runs/round2/pod4_lower_round2/common/c7sq.py`:
`vert` 49 sites in `c7sq.VERT` order, `M` 49×49 closed-neighborhood mask
(441 ordered confusable pairs incl diagonal), `verify_ensemble(rho, betas)`
expects `betas[i,u]` = `β_i^u`, conditions `Σ_u β_i^u=ρ` and
`β_i^u β_j^v=0` for `i≠j`, `M[u,v]=1`.

GNS extraction (`scripts/gns_extract.py`): loads the round-1 W08 input
`outputs/inputs/baseline_m11_x_p0.0005.json` (copy of W08
`outputs/baseline_m11_x_p0.0005.json`, sha256 recorded) and the read-only
`2026-12-20_alpha-star-c7-sq-close/checks/npa2_sdp.py` moment builders
`build_parameterization(11)`, `build_full_M2`, `build_full_L`. Top-`r` PSD
truncation of M2 (`λ`, `E`) and symmetry-permuted `G_at(i,u)` exactly as W08
`baseline_audit`. Then `H_i=Σ_u G_(i,u)`, `H0=(H_0+H_0^*)/2`,
`rho=H0/TrH0`, `betas=G/TrH0`. Orientation was checked by comparing
`verify_ensemble.cross_product_fro_max` with `raw_orth_pair01_max_fro/TrH0²`
(equal; `orientation_confirmed=True` for all d).

## Polishing method (`scripts/polish_pgd.py`, `scripts/polish_ops.py`)

General PSD β ensemble with **free common rho** (PSD, trace 1), fixed at each
projection step:
- Objective `F = Σ_{i<j} Σ_{(u,v):M=1} ||A_i^u A_j^v||_F²
  = Σ_{i<j} Σ_{u,v} M_uv Tr((A_i^u)² (A_j^v)²)` for Hermitian `A`.
- Analytic Hermitian gradient: `S_j^u=Σ_v M_uv (A_j^v)²`,
  `Q_i^u=Σ_{j≠i} S_j^u`, `G_i^u=A_i^u Q_i^u+Q_i^u A_i^u`
  (finite-difference checked).
- Outer PGD step `X=betas-αG`, followed by `proj_free(X, iters)`:
  batched PSD projection (clip negative eigenvalues), set `rho` = mean message
  sum projected PSD and trace-normalized, rescale X by `1/Tr`, shift every
  message by `D_i/49` with `D_i=rho-Σ_u X_i^u`; repeat. This alternating
  projection enforces PSD betas, equal message sums, PSD trace-1 rho.
- Backtracking line search on `F`; α grows 1.6× after accepted steps.
- Key diagnostic: at the normalized GNS candidate the gradient is purely
  normal to the fixed-rho equal-sum affine constraint
  (`||G_tangent||≈2.4e-19`), so fixed-rho PGD makes zero progress; allowing
  rho to move (the true feasibility set) unlocks descent. This explains why
  first-order fixed-rho polishing stalls at the starting residual.
- Starting points: normalized GNS arrays plus `proj_free(..., iters=10)` to
  remove the d=5,6 tiny negative eigenvalues.
- Configurations: d=4: 20 steps, α0=300, proj_iters=4; d=5: 10 steps, α0=300,
  proj_iters=3; d=6: 8 steps, α0=300, proj_iters=3. Deterministic (no random
  draws used in optimization; seed recorded).

## Arrays / manifests / reproduction

Outputs under `outputs/`:
- `inputs/baseline_m11_x_p0.0005.json` (read-only input copy)
- `gns_extract.json`, `gns_extract.log`: extraction diagnostics, orientation,
  hashes, `common.verify_ensemble` before polish.
- `arrays/gns_raw_d{4,5,6}.npz`: raw `G` (11,49,r,r), `Hs`, `H0`, `lam`.
- `arrays/gns_norm_d{4,5,6}.npz`: normalized `rho`, `betas` (before polish).
- `arrays/start_projected_d{4,5,6}.npz`: initial projected controls.
- `arrays/polished_d{4,5,6}.npz`: **polished best** `rho`, `betas`.
- `polish_d4.json`, `polish_d4.log`, `polish_d56.json`, `polish_d56.log`:
  per-step history, best step, diagnostics, verify results, hashes.
- `verify_polished.json`: fresh `common.verify_ensemble` of polished arrays.
- `SUMMARY_R2.json`: before/after table with hashes and exactness flags.
- `MANIFEST.json`: sha256 of every output/script.

Scripts (`scripts/`): `r2lib.py`, `gns_extract.py`, `polish_ops.py`,
`polish_pgd.py`, `finalize_r2.py`. Reproduce:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gns_extract.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/polish_pgd.py --ds 4 --steps 20 --alpha0 300 --proj_iters 4 --out polish_d4.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/polish_pgd.py --ds 5,6 --steps 10,8 --alpha0 300,300 --proj_iters 3 --out polish_d56.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/finalize_r2.py
```
(Requires `PYTHONPATH=scripts` when scripts are invoked from agent dir, or
equivalently run as `PYTHONPATH=scripts ... scripts/...`; all ran exit 0.)

## Status / falsifier / avoidance

- **Status: numerical near-candidates only** (polished residuals 7.17e-6,
  4.03e-6, 2.51e-6; all `>>1e-12`). Not a `povm_code` witness; `m=11` not
  manifested. `alpha*(C7⊠²) ∈ {10,11}` unchanged.
- **Falsifier:** any explicit `rho,betas` with `common.verify_ensemble`
  `residual_metric < 1e-12` (and PSD/completeness tolerances) would be a
  witness; none found. Conversely, the listed residuals and hashes can be
  independently re-run/checked; polish is a local nonconvex method, so a larger
  residual than the global minimum would not be impossible.
- **Closed-bucket avoidance:** this is the quantum lower-bound/construction route
  (`alpha*`), not a classical upper bound; avoids all closed upper-bound
  Buckets 1–37, POD1C, T4-Shearer-TC-1118, single-vertex P3^d local-field
  variance floors; no old SCS pseudo-moment is claimed as a certificate; no
  writes outside round2 agent dir; round1 read-only.
