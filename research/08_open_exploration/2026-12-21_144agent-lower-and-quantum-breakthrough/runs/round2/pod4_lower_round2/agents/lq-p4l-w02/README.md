# W02 Round 2 (R2-6, task-33) — PGD / alternating-projection continuation and polish on the general PSD β ensemble

Agent: `lq-p4l-w02` (Pod 4 Lower, tree `tree-cf3b9aaf4be9b9c1`)
Status: **numerical** (no residual `< 1e-12`; no m=11 `povm_code` manifest created)
Write scope: `runs/round2/pod4_lower_round2/agents/lq-p4l-w02/` only.

## 0. Headline (Round-2 improvements)

No 11-message zero-error code was reached; `witness_found_any = False`,
`candidate_manifest_created = False`.

| candidate | r | init crossmax | **best crossmax** | best Fo | sumres | min_eig_beta | rms_align (init -> best) | worst_align |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `pilot_r5_w05_eta_big` (from W05 `povm_5_cplx_best`) | 5 | `4.86170e-5` | **`4.50226e-5`** | `9.82109e-5` | `1.56e-16` | `+1.403e-3` | `0.4801 -> 0.4905` | `0.4922` |
| `pilot_r3_pgd_eta_big` (from round-1 PGD r3 uniform) | 3 | `7.13995e-4` | **`1.95445e-4`** (best@33) | `3.43140e-4` (final) | `1.97e-16` | `+8.18e-4` | `0.3077 -> 0.4428` | `0.709` |
| `pilot_r5_w05_cont` (standard backtracking, 20 it) | 5 | `4.86170e-5` | `4.84685e-5` | `1.00700e-4` | `2.18e-16` | `+1.98e-5` | `0.4801 -> 0.4804` | `0.5297` |
| `pilot_r3_pgd_cont` (standard backtracking, 20 it) | 3 | `7.13995e-4` | `6.46651e-4` | `5.22450e-4` | `2.67e-16` | `+6.248e-4` | `0.3077 -> 0.3083` | `0.9205` |
| `pilot_random_smoke` (r=3 random PSD, 2 it smoke) | 3 | `7.47174e-4` | `6.29113e-4` | `1.01962e-3` | `3.16e-16` | `+3.141e-4` | `-> 0.576` | `0.9535` |

- **Largest raw-residual gain:** `pilot_r3_pgd_eta_big` reduced
  `cross_product_fro_max` from `7.13995e-4` to `1.95445e-4` (~3.65×) and
  `Fo_cross` from `5.37765e-4` to `3.43140e-4` (~1.57×) in 80 PGD iterations
  (best at iter 33; final `1.99514e-4`).
- **Best raw residual overall (polish + GNS):** GNS r=36 `8.6006e-6`,
  GNS r=25 `1.6726e-5`, GNS r=16 `2.2908e-5`; best PGD-polished candidate is
  r=5 `4.50226e-5` (from W05).
- **Warm start from W05 r=5 helped:** initial `4.8617e-5` (already better than
  round-1 PGD r3 `7.14e-4`) was reduced to `4.50226e-5`.
- **Honest caveat:** scale-invariant range alignment `rms_align` *worsened*
  slightly under raw-Fo polishing (`r3: 0.3077 -> 0.4428`, `r5: 0.4801 ->
  0.4905`); the raw cross residual decreases largely by mass redistribution /
  spreading blocks rather than by making all ranges orthogonal.  The residuals
  are still `~1e-4..1e-5 >> 1e-12`; these are **numerical near-candidates only,
  not codes/certificates**.  No candidate manifest was created (only if all
  residuals `< 1e-12`).

## 1. Exact setting

Round-2 `common/c7sq.py` definitions: `rho` PSD `r×r`, `beta_i^u` PSD `r×r`
(`i=0..10`, `u=0..48`), `sum_u beta_i^u = rho` for every i,
`beta_i^u beta_j^v = 0` for `i≠j`, `u=v` or `{u,v}` edge of `C7⊠²`.

Objective (cross-product penalty) used by the PGD polisher:

```
Fo_cross(B) = 2 * sum_{i<j} sum_{u~v} ||B_i^u B_j^v||_F^2
G_i^u = 2 * sum_{j!=i} sum_{v~u} ( B_i^u (B_j^v)^2 + (B_j^v)^2 B_i^u )
```

Projection onto the convex set
`A = {B_i^u >= 0, sum_u B_i^u = rho_target for all i}` is Dykstra alternating
projections between PSD eigenvalue clipping and the linear sum-equalising
subspace (default `inner_a = 20`).  `rho_mode=input` preserves the input
ensemble's mean marginal (trace-normalised to 1); `rho_mode=uniform` uses
`rho_target = I_r/r`; `rho_mode=free` equalises marginals and rescales trace.
Scale-invariant alignment residuals are defined as in round 1:
`worst_align = max ||β_i^u β_j^v||_F/(||β_i^u||_F||β_j^v||_F)` and
`rms_align = sqrt(sum||prod||² / sum(||β_i|| ||β_j||)²)`.

### PGD variants implemented (`scripts/pgd_polish.py`)

- `pgd` — backtracking projected gradient.  At each outer iteration, starting
  from current `eta`, try up to `--halvings` (default 16) halvings by
  `--shrink` (0.5), accept if
  `Fo(B_new) < Fo(B) - max(tol_abs, tol_rel*Fo)` (`tol_rel = 1e-12`), then
  grow `eta <- min(eta_grow*eta, eta_max)` (default `eta_grow=1.2`,
  `eta_max=2.0` in the standard pilots; tuned runs used `eta0=1.0`,
  `eta_grow=1.5`, `eta_max=100.0`).
- `ap` — soft top-direction range-orthogonalisation map `zmap` preceded/followed
  by Dykstra projection (alternating-projection continuation).
- `hybrid` — PGD with a `zmap` kick every `--kick-every` steps.
- `gs_pgd` — message-wise Gauss–Seidel projected gradient with single-message
  Dykstra projections.
- Initialisation supports `betas`/`effects`/`Y`/`Q+lam`/`W` npz keys (round-1
  PGD, W05 `povm_*_best.npz`, W01 `best_frames/r*_best.npz`, W07 factor
  arrays) and `random` complex-Gaussian PSD Gram matrices seeded by `--seed`.

## 2. Runs actually completed before the Round-2 wrap-up

All outputs are in `outputs/pilot/` (JSON + `_best.npz` + `_final.npz`) and
logs in `outputs/runs/logs/`.  Commands used the mandated environment
(`CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).

1. `pilot_r3_pgd_cont` — init round-1
   `pgd_r3_uniform_s0_final.npz`; `iters=20`, `eta0=0.05`, grow 1.2, max 2.0,
   `inner_a=20`.  crossmax `7.13995e-4 -> 6.46651e-4`, Fo
   `5.37765e-4 -> 5.22450e-4`.
2. `pilot_r5_w05_cont` — init W05
   `povm_5_cplx_best.npz`; `iters=20`, same standard backtracking.
   crossmax `4.86170e-5 -> 4.84685e-5`.
3. `pilot_r3_pgd_eta_big` — init round-1 r3 uniform PGD; `iters=80`,
   `eta0=1.0`, grow 1.5, max 100.0, `inner_a=20`, `rho_mode=input`.
   crossmax `7.13995e-4 -> 1.95445e-4` best@33 (final `1.99514e-4`); Fo
   `5.37765e-4 -> 3.43140e-4`; sumres `1.97e-16`; min_eig_beta `+8.179e-4`.
4. `pilot_r5_w05_eta_big` — init W05 `povm_5_cplx_best.npz`; `iters=60`,
   `eta0=1.0`, grow 1.5, max 100.0, `inner_a=20`, `rho_mode=input`.
   crossmax `4.86170e-5 -> 4.50226e-5`; Fo `1.01008e-4 -> 9.82109e-5`;
   sumres `1.56e-16`; min_eig_beta `+1.403e-3`.
5. `pilot_random_smoke` — r=3 random PSD (`--seed 7`), `rho_mode=uniform`,
   2 iterations smoke test: crossmax `7.47174e-4 -> 6.29113e-4`; included only
   as a feasibility control for the random-init path.

**Not completed before wrap-up (honest):** the Round-2 wrap-up directive
arrived before the planned longer production sweeps, so no multi-seed r=3..8
sweep, no r=6/7/8 PGD continuation, no free-rho continuation beyond round 1
(round-1 `pgd_r3_free_s0_final.npz` remains `crossmax 7.75233e-4`), and no
GNS r=16 polishing were run.  W01 warm frames were evaluated read-only for
r=3..8 (crossmax `3.70e-2, 1.56e-2, 8.30e-3, 4.68e-3, 3.06e-3, 2.13e-3`) but
not polished.  These are recorded as unfinished follow-ups, not results.

## 3. GNS rank-16/25/36 regeneration (Upper-W08 pseudo-moment)

`scripts/gen_gns.py` re-ran the W08 GNS multiplication-operator extraction from
the degree-3 SCS `m=11 p=0.0005` pseudo-moment and saved the PSD-clipped,
trace-normalised ensembles to `outputs/gns/gns_r{16,25,36}.npz` with
`outputs/gns/gns_extraction.json`:

| r | raw min eig G | crossmax (PSD-clipped, trace 1) | sumres | min_eig_beta | rms_align = worst_align |
|---:|---:|---:|---:|---:|---:|
| 16 | `+1.632e-6` | `2.2908e-5` | `3.33e-16` | `+3.530e-6` | `0.4735` |
| 25 | `-1.996e-6` | `1.6726e-5` | `3.44e-16` | `-6.98e-19` | `0.4418` |
| 36 | `-1.999e-6` | `8.6006e-6` | `2.46e-16` | `-6.41e-19` | `0.3769` |

These are regenerated read-only inputs; the alignment ratio is identical for
every confusable pair (`worst_align = rms_align`), i.e. all extracted blocks are
proportional, and they are not codes (and were not polished).  No r=16
`povm_code` manifest: residuals `~1e-5 >> 1e-12`.

## 4. Summary outputs and paths

- `outputs/SUMMARY_R2.json` — machine-readable aggregate (5 polish runs + GNS
  extraction + sha256 receipts of best arrays; `witness_found_any=false`,
  `candidate_manifest_created=false`).
- `outputs/SUMMARY_R2.md`, `outputs/SUMMARY_R2.stdout.txt` — captured summary.
- `outputs/pilot/pilot_r3_pgd_eta_big_best.npz` / `_final.npz` / `.json` —
  best r=3 (crossmax `1.95445e-4`/final `1.99514e-4`).
- `outputs/pilot/pilot_r5_w05_eta_big_best.npz` / `_final.npz` / `.json` —
  best polished r=5 (crossmax `4.50226e-5`).
- `outputs/pilot/pilot_r3_pgd_cont*`, `pilot_r5_w05_cont*`,
  `pilot_random_smoke*` — standard backtracking / smoke records.
- `outputs/gns/gns_r{16,25,36}.npz`, `gns_extraction.json`.
- `scripts/w02lib.py`, `scripts/ap_dr_general.py`, `scripts/pgd_polish.py`,
  `scripts/gen_gns.py`, `scripts/summarize_r2.py` (copies of round-1 helpers
  live here and import the Round-2 `common/c7sq.py`).

## 5. Reproduction

From this agent directory:

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pgd_polish.py \
  --init-npz ../../../../round1/pod4_quantum_alpha/lower/agents/lq-p4l-w02/outputs/ap_dr/pgd_r3_uniform_s0_final.npz \
  --iters 80 --eta0 1.0 --eta-grow 1.5 --eta-max 100 --inner-a 20 \
  --rho-mode input --log-every 10 --no-align-log --out outputs/pilot --tag pilot_r3_pgd_eta_big

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/pgd_polish.py \
  --init-npz ../../../../round1/pod4_quantum_alpha/lower/agents/lq-p4l-w05/outputs/candidates/povm_5_cplx_best.npz \
  --iters 60 --eta0 1.0 --eta-grow 1.5 --eta-max 100 --inner-a 20 \
  --rho-mode input --log-every 10 --no-align-log --out outputs/pilot --tag pilot_r5_w05_eta_big

CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gen_gns.py

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  scripts/summarize_r2.py
```

## 6. Falsifier / status

Any explicit PSD `rho, beta_i^u` with all residuals `< 1e-12` (and exact
rationalisation) would falsify the negative result; `pgd_polish.py` checks
`common.verify_ensemble` and would call `common.save_candidate` + create a
candidate directory only in that case.  None exists.  The bracket
`10 <= alpha*(C7⊠²) <= 11` is unchanged.  All residuals here are numerical
near-candidates and controls only (`checked_noncertificate`).

## 7. Closed-bucket avoidance

Quantum lower-bound feasibility search only; no classical upper-bound bucket
1–37 is revived or dressed up.  Round-1 and other pods were read-only inputs;
writes are confined to `runs/round2/pod4_lower_round2/agents/lq-p4l-w02/`.
CPU only; no git, no installs, mandated interpreter and
`CUDA_VISIBLE_DEVICES=""` on every Python invocation.
