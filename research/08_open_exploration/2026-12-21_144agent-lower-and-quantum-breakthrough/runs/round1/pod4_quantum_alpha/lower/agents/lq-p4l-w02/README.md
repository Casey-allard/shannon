# W02 — Sinkhorn / alternating-projection / Douglas–Rachford feasibility search on the GENERAL PSD β ensemble (C7⊠², m=11)

Agent: `lq-p4l-w02` (Pod 4 Lower, tree `tree-cf3b9aaf4be9b9c1`)
Status: **numerical** (0 witnesses found; not an exclusion proof)

## Bottom line

No 11-message zero-error entanglement-assisted POVM code on `C7⊠²` was found in
any of the searches below.  The general PSD β ensemble (not rank-one-per-site)
was searched exactly parametrised as block frames with `K` rows per site,
`K=1..r` (`K=r` complete), together with softening alternating projections,
Douglas–Rachford, projected gradient and Sinkhorn/NNLS orthogonal-support
balancing, for ranks `r=3..12`.  `witness_found_any = False`; no run reached a residual below
`1e-12`.

Headline residuals (see `outputs/SUMMARY.json` / `outputs/SUMMARY.md`):

| Metric | Run | r | K | Value |
|---|---|---:|---:|---|
| best raw residual metric `max(sumres, rawmax)` | `ap_r3_uniform_ztop1_s0` | 3 | 3 | rawmax `1.145e-4`, Fo `5.692e-4`, sumres `2.08e-16` |
| best rawmax | same | 3 | 3 | `1.145e-4` |
| best RMS range alignment `rms_align` | `r12_K1_random_s0` | 12 | 1 | `0.10056` |
| best worst-case range alignment `worst_align` | `r3_K1_random_s1` | 3 | 1 | `0.62608` |
| best raw cross objective Fo | `pgd_r3_uniform_s0` | 3 | 3 | `5.378e-4` |

The raw residual is **not** by itself evidence of near-feasibility: the AP r=3
uniform state spreads mass over all 49 sites with every one of the 539 blocks
positive definite (all 1617 eigenvalues positive, in `[0.0034, 0.0102]`), so
cross products are small merely because each block is small.  Its scale-
invariant range-alignment residuals are `worst_align=0.707`, `rms_align=0.669`.
The scale-invariant best RMS alignment (`0.1006` at r=12) still has a worst
confusable pair with alignment `0.929`; every run has a worst-pair alignment of
at least `0.626`, i.e. some two ranges remain strongly overlapping.  Exact
feasibility requires all alignments `0`.

## 1. Exact formulation

Unrestricted CLMW/Li–Zuiddam ensemble (`lower/common/c7sq.py`, imported
read-only): find `r >= 1`, PSD `rho`, PSD `beta_i^u` (`i=0..10`, `u=0..48`) with

```
sum_u beta_i^u = rho                         for every message i
beta_i^u beta_j^v = 0                        for i != j, u confusable v
```

where `u~v` means `u=v` or `{u,v}` an edge of `C7⊠C7` (49 vertices, 196 edges,
closed neighborhood size 9, 441 ordered confusable pairs).

**Block-frame parametrisation (N=49K rows, K=1..r).**
`beta_i^u = B_i^{u*} B_i^u` with `B_i^u in C^{K x r}`; stacking gives
`W_i in C^{49K x r}` and `W_i^* W_i = rho`.  Because `beta` is PSD,
`beta_i^u beta_j^v = 0  <=>  B_i^u (B_j^v)^* = 0` (a K×K matrix), since
`Tr(beta_i^u beta_j^v) = ||B_i^u (B_j^v)^*||_F^2`.  Diagonalising `rho` by a
common unitary gives `rho = diag(lam^2)` and `W_i = Q_i diag(lam)` with
`Q_i^* Q_i = I_r` (complex Stiefel).  `K=r` is the complete general-PSD ansatz
at rank r; `K=1` is the old rank-one-per-site baseline.  Objective
`Fo = 2 sum_{i<j} sum_{u~v} ||B_i^u (B_j^v)^*||_F^2 = 0` iff all zero-product
conditions hold; the frame equalities hold identically by construction.

Scale-invariant alignment metrics (added because Fo is not scale-invariant):

```
worst_align = max_{i!=j,u~v} ||beta_i^u beta_j^v||_F / (||beta_i^u||_F ||beta_j^v||_F)
rms_align   = sqrt( sum ||beta_i^u beta_j^v||_F^2 / sum (||beta_i^u||_F ||beta_j^v||_F)^2 )
```

## 2. Scripts (all deterministic, CPU only, run with mandated interpreter)

Every invocation used `CUDA_VISIBLE_DEVICES=""` and exactly
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

- `scripts/w02lib.py` — graph/mask helpers, block-frame objective + analytic
  gradient (dense and neighbor-list forms, finite-difference checked to
  `2.6e-10`), residual reports, scale-invariant alignment metrics, exact
  classical m=10 calibration (`Fo=0` for K=1,2,4), cap conversion utilities.
- `scripts/block_frame_opt.py` — general-PSD block-frame search (Adam on
  `(complex Stiefel)^m x positive-sphere`), `--r`, `--K`, `--steps`, `--lr`,
  `--seed`, `--init {random,warm,warm_perturbed,warm_all,npz}`, `--rho` via
  lam kind; saves best Q/lam/betas/rho `.npz`, residual report and optional
  `CANDIDATE_*` through `common.save_candidate` if numeric feasibility holds.
- `scripts/ap_dr_general.py` — alternating projection, Douglas–Rachford,
  projected gradient and zmap-only dynamics on general PSD `beta`: Dykstra
  projection onto `A={beta>=0, equal/fixed rho}`, soft top-direction
  range-orthogonalisation map `T_Z`, backtracking PGD with analytic gradient;
  outputs history, `common.verify_ensemble` audit, `.npz`.
- `scripts/subspace_sinkhorn.py` — Sinkhorn/NNLS (and multiplicative) matrix
  scaling for fixed directions + orthogonal-support alternation.
- `scripts/summarize_w02.py` — aggregates all run JSONs, computes alignment
  metrics from stored arrays, saves best candidates with hashes, writes
  `outputs/SUMMARY.json` and `outputs/SUMMARY.md`.

## 3. Results

### 3.1 Block-frame Adam: K=1 baseline vs K=r complete general PSD

Raw Fo (smaller better; `rho` trace normalised to 1, uniform `lam` init):

| r | K=1 seed0 | K=1 seed1 | K=r seed0 | K=r steps | rms_align K=1 | rms_align K=r |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0.7929 | 0.9544 | 0.8369 (K=3) | 800 | 0.234 / 0.259 | 0.271 |
| 4 | 0.4746 | 0.5467 | 0.6244 (K=4) | 800 | 0.191 / 0.191 | 0.204 |
| 5 | 0.4667 | — | 0.4807 (K=5) | 550 | 0.174 | 0.179 |
| 6 | 0.3995 | — | 0.3910 (K=6) | 450 | 0.153 | 0.148 |
| 8 | 0.3412 | — | 0.3089 (K=8) | 200 | 0.137 | 0.132 |
| 10 | 0.2622 | — | — | — | 0.118 | — |
| 12 | 0.1905 | — | — | — | 0.101 | — |

Full `K=r` (complete general PSD) gives no material improvement over `K=1` at
the same rank: same order of magnitude Fo and alignment, sometimes worse (r=4)
and at best marginal (r=6/8).  Worst-pair alignment remains `0.63–1.00` in
every run.  All runs have `sum_residual <= 1e-15` and `min_eig_beta >= -1e-16`
(PSD/sum feasibility is easy; the zero-product constraints are the obstruction).

### 3.2 Alternating projections (AP), Douglas–Rachford (DR), PGD

- **AP, r=3, uniform rho, soft top-1 zmap**: converges to a **period-2 orbit**
  (`||B_k - B_{k-2}|| = 0.19198`, `||B_k - B_{k-1}|| = 0.19285` constant),
  with Fo `5.6919e-4`, rawmax `1.1449e-4`, sumres `2.08e-16`, `min_eig_beta =
  3.406e-3 > 0`.  Averaging the two orbit points lowers Fo to `3.7348e-4`
  (rawmax `8.98e-5`, `min_eig_beta 5.092e-3`).  Every block is full rank, so
  this is an interior near-orthogonal (not feasible) configuration:
  `worst_align=0.707`, `rms_align=0.669`.
- **AP, r=3, free rho**: rho collapses toward singular
  (`min_eig_rho` ~ `1e-17..1e-4`), Fo oscillates O(`1e-3`–`5e-2`), never
  approaches zero; `worst_align` ~1.0, `rms_align` ~0.997.
- **DR, r=3, uniform**: the soft zmap is not a true projection, so DR diverges
  (`Fo 1.125e5`, rawmax `46.9`, sumres `59.6`, `min_eig_beta -0.858`).
- **PGD, r=3**: uniform rho reaches Fo `5.378e-4`, rawmax `7.14e-4` in 40
  iterations (`worst_align 0.918`, `rms_align 0.308`); free rho stagnates at
  Fo `1.206e-3`.  Still nowhere near 1e-12.
- The original hard full-support zmap annihilates dense random PSD input in one
  step (neighbors span all of `C^r`), which motivated the soft top-direction
  map; recorded in pilot runs.

### 3.2b PGD r=3 near-feasible general-PSD ensembles (priority record)

Files: `outputs/ap_dr/pgd_r3_uniform_s0_final.npz` (keys `betas` shape
11×49×3×3, `rho` 3×3), `outputs/ap_dr/pgd_r3_uniform_s0.json`,
`outputs/ap_dr/pgd_r3_free_s0_final.npz`,
`outputs/ap_dr/pgd_r3_free_s0.json`.

**Exact PGD formulation.**
State `B` is the general PSD ensemble `beta_i^u in Herm(3)` (11×49 blocks),
initialised from `random_psd` (complex Gaussian Gram matrices `X^*X`, scaled so
`Tr(rho)=1`, seed 0).  Penalty/objective is the cross-product residual

```
Fo_cross(B) = 2 * sum_{i<j} sum_{u~v} ||B_i^u B_j^v||_F^2 ,
```

whose analytic Hermitian gradient is
`G_i^u = 2 * sum_{j != i} sum_{v~u} ( B_i^u (B_j^v)^2 + (B_j^v)^2 B_i^u )`
(derivation checked by finite differences, relative error `2.8e-10`).  Each
outer PGD step is

```
B <- proj_A( B - eta * G )         (then trace normalisation for free rho)
```

where `proj_A` is the Dykstra projection (20 inner alternating projections
`proj_P` = PSD eigenvalue clipping, `proj_E` = subtract
`(sum_u B_i^u - rho_target)/49` from every block) onto
`A = {B_i^u >= 0, sum_u B_i^u = rho_target for every i}`.  For `--rho uniform`
the target is fixed `rho_target = I_3/3`; for `--rho free` the target is the
mean marginal and the iterate is rescaled to `Tr(rho)=1`.  Backtracking: step
size starts at `eta = 0.05`; at each outer iteration up to 12 halvings are
tried and the step is accepted if `Fo_cross(B_new) < Fo_cross(B) - 1e-16`
(otherwise `eta <- eta/2`); on acceptance `eta <- min(1.2*eta, 2.0)`.
Each run is **40 outer iterations**, `--inner-a 20`, `--log-every 5`,
`--eta 0.05`.  (No PGD iterations beyond these 40 were run.)

**Results (lead independently re-verified with `common.verify_ensemble`):**

- `pgd_r3_uniform_s0` (near-feasible general-PSD beta ensemble at r=3, NOT
  feasible, NOT a code/certificate): final `Fo_cross = 5.37765e-4`,
  `cross_product_fro_max = 7.13995e-4`, `sum_residual = 2.08e-16` (lead's
  independent audit: `1.67e-16`), `min_eig_rho = 0.333333 = 1/3`,
  `min_eig_beta = +6.29e-4` (JSON `6.291e-4`).
  Iterate trajectory `Fo`: k=0 `1.04562e5` (after initial projection; raw
  initial Gram is unnormalised), k=5 `0.16026`, k=10 `0.0248001`, k=15
  `0.00517089`, k=20 `0.00135948`, k=25 `7.29697e-4`, k=30 `6.09430e-4`,
  k=35 `5.62878e-4`, k=40 `5.37765e-4`; step norms `0.1256 -> ... -> 0.002895`.
  Scale-invariant: `worst_align = 0.9175`, `rms_align = 0.3077`.
- `pgd_r3_free_s0` (near-feasible, not feasible): `Fo_cross = 1.20601e-3`,
  `cross_product_fro_max = 7.75233e-4`, `min_eig_beta = -4.148e-18`
  (lead audit `-4.1e-18`, numerically PSD), `sum_residual = 2.79e-16`; it
  stagnates from k=25 onward (`Fo = 1.20601e-3`), `worst_align = 0.947`,
  `rms_align = 0.569`.

Both residuals (`~7e-4` cross-product Frobenius) are `>> 1e-12` and therefore
are **numerical near-feasibility only**, neither an exact code nor a
certificate.  They are the closest general-PSD (K=r) candidates retained from
this seat.

### 3.3 Sinkhorn / NNLS orthogonal-support balancing

- NNLS Sinkhorn balancing of random r=3 uniform directions leaves sum residual
  `~0.02` after 15 outer iterations (Fo `0.16`, `worst_align=1.0`,
  `rms_align=0.693`) — random directions do not admit a common-rho nonnegative
  scaling.
- Free-rho Sinkhorn diverges (Fo `15.5`, sumres `0.638`, rms_align `0.86`).
- Fixed-direction scaling alone is insufficient; combined with soft
  orthogonalisation it is much worse than AP/PGD/Adam.

### 3.4 Best-candidate arrays and manifests

`outputs/best_candidates/{best_raw_residual,best_rms_alignment,best_worst_alignment}/`
contain `candidate.npz` (rho, betas) plus `candidate.manifest.json` with
shape/dtype/sha256 receipts, saved via `common.save_candidate`.  These are
**infeasible candidates stored for audit only**, not witnesses.

## 4. Interpretation / falsifier

Numerical negative evidence only: finite nonconvex searches from a finite set
of deterministic seeds do not exclude an m=11 code at larger r or in another
basin.  A witness would require some `r >= 1` and PSD `rho, beta_i^u` with all
residuals `<= 1e-12` (then exact/rational verification per `WITNESS_FORMAT.md`).
Any explicit array file with `sum_residual`, `cross_product_fro_max`,
`min_eig_rho`, `min_eig_beta` all `>= -1e-12` / `<= 1e-12` from these scripts
would immediately be saved as `CANDIDATE_*` and flagged; none exists here.
The two-cycle AP state and every best candidate are explicit falsifiers of the
claim that these methods approached feasibility.  The bracket
`10 <= alpha*(C7⊠²) <= 11` is unchanged.

## 5. Reproduction

From this agent directory (`.../lower/agents/lq-p4l-w02`):

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/w02lib.py

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/block_frame_opt.py \
  --r 4 --K 4 --steps 800 --seed 0 --init random --out outputs/block_frame

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/ap_dr_general.py \
  --method ap --r 3 --iters 350 --seed 0 --init random_psd --rho uniform \
  --z-top 1 --inner-a 20 --out outputs/ap_dr

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/subspace_sinkhorn.py \
  --r 3 --iters 15 --seed 0 --init random_psd --z-top 1 --balancer nnls \
  --rho uniform --out outputs/sinkhorn

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/summarize_w02.py
```

## 6. Files

- `scripts/w02lib.py`, `scripts/block_frame_opt.py`, `scripts/ap_dr_general.py`,
  `scripts/subspace_sinkhorn.py`, `scripts/summarize_w02.py`
- `outputs/SUMMARY.json`, `outputs/SUMMARY.md`
- `outputs/block_frame/*.json`, `*_best.npz`, `logs/`
- `outputs/ap_dr/*.json`, `*_final.npz`, `logs/`
- `outputs/sinkhorn/*.json`, `*_final.npz`, `logs/`
- `outputs/pilot/` (early pilots)
- `outputs/best_candidates/*/candidate.npz`, `candidate.manifest.json`
- `submission.json`, this `README.md`

Stray artifacts originally written under `lower/agents/outputs/{block_frame,pilot}`
(before the default/relative `--out` path was clarified) were moved into this
agent's `outputs/`; scripts' default `--out` now resolves to
`<agent>/outputs/...`.

## 7. Closed-bucket avoidance

This is a quantum lower-bound feasibility search only.  No classical upper-bound
bucket 1–37 is revived or dressed up; no protected paths, other pods or Upper-
half Round-1 outputs were modified or read.  General PSD `beta_i^u` (rank > 1
per site, K=r) is included, not only rank-one-per-site.
