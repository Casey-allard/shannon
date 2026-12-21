# p6_w09 — Unified FFT & Clique-Cover Verification Harness (d=1..7)

Pod: `pod6_redteam` | Status: `numerical` (verification harness, not a candidate bound) | `is_candidate: false` | `gate_passed: false`

## Summary

[script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w09/script.py) implements a 16 GB RAM-aware (12 GiB default soft budget) pure-NumPy verification harness for `Z_7^d` (`d=1..7`, plus a generalized `Z_5^d` sanity check on `C_5^1, C_5^2`), with full captured evidence in [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w09/output.json):

- **Exact integer separable clique-cover convolution (`y = 1_{0,1}^d * x`):** computed in-place axis-by-axis using a single `(1/n)`-size boundary slab buffer (no full-array `np.roll` copy), using minimal safe integer dtype (`uint8` for 0-1 indicators on `d=1..7`, so `d=7` stores `y` in 804 KiB).
- **Memory-safe NumPy FFT (`np.fft.rfftn`):** exploits Hermitian symmetry of real inputs (last axis length `4` instead of `7`), accumulates primal Parseval (`sum |xhat|^2 = 7^d sum x^2`), weighted Parseval (`sum w(chi)|xhat|^2 = 7^d sum y^2`, `w(chi) = prod 4 cos^2(pi chi_j / 7)`), convolution-theorem residuals (`yhat = khat * xhat`), and `b`-shell energies (`b(chi) = |{j : chi_j in {3,4}}|`) slice-by-slice along axis 0 without materializing extra `7^d` kernel arrays.
- **Runtime & memory:** entire `d=1..7` suite completes in `0.937 s` (`d=7` estimated array peak `22.33 MiB`, process peak RSS `262.5 MiB`, well within the 12 GiB ceiling inside 16 GB RAM).

## What Is Verified Exactly vs. Only Numerically

- **Exact integer arithmetic (code-verified, not Lean):**
  - `y = 1_{0,1}^d * x` matches direct brute-force cyclic summation entry-by-entry on random signed integer and binary tensors at `d=1, 2, 3`.
  - `max(y) <= 1` agrees with exact pairwise `C_7^{box d}` conflict checking at `d=1, 2, 3` (including verified 0-conflict independent sets `M=3`, `M=10`, `M=30`) and on all five staged `d=4..7` records (`dup_count = 0`, `pairwise_conflicts = 0`, `y_max = 1`, `y_sum == y_sq_sum == 2^d * M`).
  - Conflict canaries injecting one adjacent vertex (`v_0 + e_0 mod 7`) are detected (`y_max = 2`) on all five staged records (`y_gt1_count = 11, 25, 44, 100, 100`).
  - Heavy `b=1` mode ranks over `F_7` (`|xhat(chi)|/M > 0.25`) are computed by exact Gaussian elimination mod 7.
- **Numerical (float64 IEEE-754):**
  - `rfftn` matches direct brute-force DFT across **all** `7^d` frequencies at `d=1, 2, 3` (`rel_err = 1.97e-16, 3.65e-16, 5.82e-16`); float64 FFT convolution matches brute force (`max_abs_err <= 1.42e-14`).
  - `C_5^1` (`M=2`) and `C_5^2` (`M=5`) sanity checks pass (`parseval_x_rel_err = 0.0`, `parseval_y_rel_err <= 1.14e-16`, `scaled_y_l2_over_2rho_d = 1.0`).
  - Staged `d=4..7` records:

| Record | `d` | `M` | `y_max` / conflicts | `parseval_x` rel err | `parseval_y` rel err | Conv thm max err | `max|xhat|/M` | `b=0` non-DC % | `b=1` % | `b=1..3` % | Heavy `b=1` (count / F7 rank) | E2 exact match? | Time (s) |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---|---:|
| `d4_M108` | 4 | 108 | `1` / `0` | `2.24e-16` | `0.00e+00` | `8.85e-14` | `0.682408` | `7.2497` | `63.7228` | `92.5109` | `32` / `4` | no (distinct witness) | `0.0008` |
| `d5_M367` | 5 | 367 | `1` / `0` | `1.51e-16` | `3.02e-16` | `6.43e-13` | `0.681036` | `6.0585` | `53.2723` | `91.5027` | `50` / `5` | no (distinct witness) | `0.0028` |
| `d6_M1109` | 6 | 1109 | `1` / `0` | `1.14e-16` | `1.14e-16` | `3.57e-12` | `0.527448` | `4.4355` | `38.6619` | `89.0550` | `52` / `6` | no (distinct witness) | `0.0119` |
| `d7_M3670` | 7 | 3670 | `1` / `0` | `0.00e+00` | `1.58e-16` | `3.80e-11` | `0.711264` | `1.7495` | `19.6750` | `88.4381` | `66` / `7` | no (distinct witness) | `0.0924` |
| `d7_M3686` | 7 | 3686 | `1` / `0` | `0.00e+00` | `3.14e-16` | `2.12e-11` | `0.692482` | `2.0461` | `24.1865` | `89.3687` | `70` / `7` | **yes** | `0.1025` |

## What Was Killed / Not Claimed

- **Not a bound or theorem:** This harness produces zero asymptotic upper-bound claims on `Theta(C_7)` and zero Species-1 all-`d` certificates (`is_candidate: false`). It does not bypass Buckets 9, 12, 18, 21, or 22, nor does it use any auto-rejected relaxation family.
- **Provenance note on §6 E2 cross-check:** Only `d7_M3686` matches `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E2 identically (to all printed digits, with heavy `b=1` threshold `0.25` yielding exactly `70` modes of rank `7/7`). The other four staged `stage22` witness files (`d4_M108`, `d5_M367`, `d6_M1109`, `d7_M3670`) are valid 0-conflict independent sets of the same `(d, M)` with full `d/d` heavy `b=1` rank, but are distinct realizations from those summarized in §6 E2 (notably `d6_M1109` has `max|xhat|/M = 0.527448` vs. E2's `0.679184`).

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w09/script.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w09/output.json
```
