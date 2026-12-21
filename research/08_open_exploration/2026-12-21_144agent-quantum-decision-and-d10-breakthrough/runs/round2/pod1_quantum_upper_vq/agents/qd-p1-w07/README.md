# qd-p1-w07 — Round 2: long SCS convergence on the corrected VQ-strengthened m=11 model

| field | value |
|---|---|
| pod / tree / task | `pod1_quantum_upper_vq` / `tree-a7e8c2de89848c9d` / `task-41` |
| assignment | long SCS convergence on the finalized V_Q-strengthened degree-4 clique-localizer SDP; max-p and homogeneous `C_VQ ∩ {p=1}` feasibility test |
| status | **SCS diagnostic only — NO certificate, no exclusion.** On the corrected-sign model, max-p stays at `p ≈ 0.0204065 ≈ 1/49` (dual bound `0.02040605`, gap `4.71e-7`); homogeneous test did not report infeasible and produced no negative Farkas pairing |
| solver | SCS 3.4.0 (diagnostic only), single-threaded BLAS, `CUDA_VISIBLE_DEVICES=""`, Python `-B -W error` |

## Erratum / model used

The initial Round-2 export (≈11:11 ET) stacked the 10 new V_Q PSD blocks as
`+R` in `Apsd`; with the conic convention `A x + s = b` that enforced
`−K_V(x) ⪰ 0` (invalid). The lead corrected the export at ≈11:23 ET to `−R`
(slack `b − A x = +svec(K_V(x))`); good, because our first load attempt
detected the mid-write file. **All results here use only the corrected files**
(verified byte hashes at load time):

* `model/VQ_red4208_Apsd_rowmajor.npz` sha256 `3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457`
* `model/VQ_red4208_Aineq44.npz` sha256 `4d5a0032101245490be0539add1d8efaa90429e95f921cf456cca01383caef2c`
* `model/VQ_red4208_q.npy` sha256 `7049a514fa578282ca2162ce2b8053ee001b8bdaa01b7960da34c78231482735`
* `model/VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`
* `VQ_MODEL_INTERFACE.md` (with ERRATUM paragraph) sha256 `49f5f472cfcd05d90ec81620697d4314047a6ac400bc7ba13b00c21a2912ae70`

Pre-erratum Round-1/Round-2 runs (including `scs_vq_probe` p≈1.70e-4 and the
lead's old `scs_long1/scs_longF1`) are **withdrawn** and are not cited as
evidence. They solved the invalid `K_V ⪯ 0` model.

**Model used:** `VQ_red4208_*` — 4,208 variables `z` (equalities eliminated
exactly via `VQ_T_4208_float`, `p = z[0]`), 44 nonneg rows + 32 PSD blocks
(22 prior `old:*`/`clique_K:*` + 10 `VQ:*`), 33,048 svec rows (`ssize=32`),
row-major SCS convention (upper-triangle √2-scaled); total `A` shape `33092×4208`,
nnz `6,811,522`; `b_psd[3444]=1`, `b_ineq[1]=1`, `q=-e_0` (min `-p`);
`VQ_red4208_Aineq44` + `bineq` store the 44 linear inequalities including `49p≤1`.

## Runs (all on corrected-sign model, SCS 3.4.0, verbose logs saved)

### 1. Long max-p: `maxp_red_long`

Settings: `eps_abs=eps_rel=1e-8`, `eps_infeas=1e-9`, `max_iters=500000`,
`time_limit_secs=1800`, `normalize=1`; row-major reduced 4208 model.

| quantity | value |
|---|---:|
| status | `solved (inaccurate - reached time_limit_secs)` |
| iterations | **3551** |
| elapsed | 1852.3 s (setup 49.5 s + solve 1800 s) |
| `p = z[0]` | **0.020406522735677807** |
| SCS `pobj` (`-p`) | −0.020406522735677803 |
| SCS `dobj` | −0.0204060518162652 |
| dual bound `b^T y` | **0.020406051816265196** |
| primal − dual bound | **4.709e-7** |
| SCS `res_pri` / `res_dual` / `gap` | 8.04e-5 / 1.99e-5 / 4.71e-7 |
| independent `ineq_viol_max` | **0.0** |
| independent `min_psd_eig` (slack `b-Az`) | **−6.238e-5** (worst block `old:E_triv` b8; b0 old:A1_triv −5.23e-5; b6 old:B2_triv −4.38e-5; b4 old:B1_triv −4.09e-5) |
| dual PSD min eig | −3.87e-17 (all dual blocks numerically PSD) |
| dual stationarity `‖A^T y + q‖∞` | 1.985e-5 |
| dual linear min | 0.0 |
| `x/y/s` SHA-256 | `47c399ba…` / `27e81208…` / `1fc02356…` |

Trajectory (from verbose log): `-p` at iters 250/500/750/1000/1250/1500/2000/2500/3000/3551:
−0.0204 throughout after iter ~250; primal residual 6.98e-5 → 4.27e-5 → 1.19e-4 →
1.08e-4 → 7.40e-5 → 5.50e-5 → 6.79e-5 → 7.16e-5 → 7.62e-5 → 8.04e-5;
dual residual 6.96e-3 → 8.74e-4 → 5.09e-4 → 1.39e-5 → 2.22e-4 → 2.90e-4 →
7.19e-5 → 3.96e-5 → 3.27e-5 → 1.99e-5; gap → 4.71e-7; scale → 6.24e-5.
**p did not approach 0; SCS did not report infeasible; p stays ≈ 1/49
(`1/49 = 0.0204081633`; p is 1.64e-6 below the cap, dual bound 2.11e-6 below).**

### 2. Homogeneous `C_VQ ∩ {p=1}`: `homog_red_long`

Settings: same reduced model, variables `[z; t]` (4209), constraints
`[Aineq, −bineq][z;t]+s=0`, `[Apsd, −bpsd][z;t]+s=0`, plus zero-cone row
`z[0]=p=1` (`b[0]=1`), `c=0`; `eps_abs=eps_rel=1e-7`, `eps_infeas=1e-8`,
`max_iters=500000`, `time_limit_secs=1200`.

| quantity | value |
|---|---:|
| status | `solved (inaccurate - reached time_limit_secs)` — **not infeasible** |
| iterations | **2201** |
| elapsed | 1254.5 s (setup 43.4 s + solve 1200 s) |
| `p` (z0) | 1.0000000247 |
| `p_eq_resid` | 2.47e-8 |
| scaling `t` | 118.033214 |
| `p/t` | 0.008472192 |
| independent `ineq_viol_max` | 4.04e-5 |
| independent `min_psd_eig` | **−5.70e-3** (worst blocks: b6 `old:B2_triv` −5.70e-3, b8 `old:E_triv` −5.55e-3, b0 `old:A1_triv` −4.83e-3, b4 `old:B1_triv` −3.77e-3) — *not converged to feasibility* |
| `b^T y` (≈ dual pairing for p=1 row) | **+9.75e-7** (not negative) |
| dual PSD min eig | −9.41e-17 |
| dual stationarity `‖A^T y‖∞` | 1.13e-3 |
| SCS `res_pri` / `res_dual` / `gap` | 9.46e-3 / 1.13e-3 / 9.75e-7 |
| `x/y/s` SHA-256 | `45d29024…` / `71c9b43d…` / `baff72a7…` |

**No infeasibility certificate:** SCS did not return `infeasible`, the dual PSD
blocks are PSD to ~1e-16, but the pairing with the `b` vector is `+9.75e-7`
(positive, ≈0) and dual stationarity is 1.13e-3 — this is not a Farkas
witness `A^T y=0, b^T y<0`. The primal iterate has `t=118`, `p/t=0.00847`
and small negative eigenvalues (−5.7e-3); it is an inaccurate feasibility
iterate, not a feasible point. Consistent with the max-p result: the corrected
VQ model appears feasible near `p≈1/49`, so no exclusion.

### 3. Smoke / process notes

* `smoke_maxp` (6 iterations, `eps=1e-6`) only verified the loader/sign convention
  (`p=0.02829`, gap 1.32e-2, min eig −3.47e-2; not evidence).
* A first homogeneous launch had `b[0]=0` by mistake (enforcing `z[0]=0`), was
  trivially "solved" at `x=0`, and was discarded (files removed; not cited);
  the run above uses the corrected `b[0]=1`.
* Pre-erratum files/numbers are not used; the corrected model hashes were
  re-verified while the long runs were running (all 18 manifest files matched).

## Interpretation (honest)

* **Corrected-sign VQ model max-p ≈ 1/49:** both primal p (`0.02040652`) and
  the dual upper bound (`0.02040605`) sit within `~2e-6` of the cap
  `1/49 = 0.020408163`, with gap `4.71e-7`. There is **no drop of p toward 0**
  and **no SCS infeasibility report**. The V_Q Gram localizer `K_V ⪰ 0` adds
  a valid constraint but does not shrink the degree-4 clique-localizer
  relaxation enough to exclude m=11.
* The earlier near-infeasible signal came from the `+R` export (enforcing the
  invalid `K_V ⪯ 0`); after the sign fix it disappears. The Round-1
  `scs_vq_probe` p≈1.70e-4 is likewise withdrawn.
* **Not a certificate:** SCS status is inaccurate (time limit), primal min
  eig ≈ −6e-5, residuals ~1e-5–1e-4; dual point has stationarity 2e-5. No
  rational/interval dual and no Farkas object were obtained.
* `alpha*(C7⊠²) ∈ {10,11}` remains open; no upper-bound claim.

## Files

| file | contents |
|---|---|
| `scripts/run_scs_vq.py` | generic SCS driver: `--task maxp|homog --variant red|full`, warm-start support, row-major svec, independent primal/dual diagnostics, receipts + xy npz |
| `outputs/log_maxp_red_long.txt` | full verbose SCS iteration log for the corrected max-p run |
| `outputs/maxp_red_long_receipt.json` | receipt (status, iterations, p, dual bound, residuals, all block eigenvalues, hashes) |
| `outputs/maxp_red_long_xy.npz` | raw `x` (z, 4208), `y` (33092), `s`, `x_full` (4957) |
| `outputs/log_homog_red_long.txt` | full verbose log for homogeneous p=1 run |
| `outputs/homog_red_long_receipt.json` | receipt for homogeneous run |
| `outputs/homog_red_long_xy.npz` | raw `x` ([z;t], 4209), `y` (33093), `s` |
| `outputs/smoke_maxp_receipt.json`, `outputs/smoke_maxp_xy.npz` | 6-iteration smoke test (sign/loader check only) |

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w07
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u scripts/run_scs_vq.py \
  --task maxp --variant red --time-limit 1800 --eps-abs 1e-8 --eps-rel 1e-8 \
  --eps-infeas 1e-9 --max-iters 500000 --tag maxp_red_long \
  > outputs/log_maxp_red_long.txt 2>&1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error -u scripts/run_scs_vq.py \
  --task homog --variant red --time-limit 1200 --eps-abs 1e-7 --eps-rel 1e-7 \
  --eps-infeas 1e-8 --max-iters 500000 --tag homog_red_long \
  > outputs/log_homog_red_long.txt 2>&1
```
