# p3_w16 — 4D–7D Exact FFT Shell Profiles & Bohr Rank (Staged Record Codes)

**Pod:** `pod3_globald`  
**Status:** `numerical` (empirical record-code profiling; exact integer checks for independence, $\mathbb{F}_7$-rank, additive energy, and coset counts; float64 FFT to `< 1.2e-15` relative Parseval/Lovász/box-`w` error).  
**Candidate:** `false` (`gate_passed: false` — diagnostic dataset for Pod 3 synthesis, not an upper-bound candidate).

## Files
- [script.py](script.py) — CPU-only exact loader, dual zero-conflict verifier, 4D–7D FFT shell analyzer, exact mod-7 Gaussian elimination Bohr-rank analyzer, and coset-concentration scanner (plus self-contained `C_5^1`, `C_5^2`, nonlinear keyed-flat `C_5^4`, `C_7^1`, `C_7^2` calibration controls).
- [output.json](output.json) — Complete structured JSON profile (schema `p3_w16_fft_shell_bohr_profiles_v1`) with SHA-256 input hashes, `summary_table`, per-record `b=0..d` and Hamming-weight shells, top-20 conjugate pairs (overall and `b=1`), threshold & threshold-free rank curves, mass-capture curves, nested Bohr-box concentrations, and calibration controls.
- [submission.json](submission.json) — Tournament metadata record.

## Exact Verification Summary (Prior to FFT)
All five staged record codes pass **dual independent exact integer zero-conflict checks** (`max(1_{{0,1}^d} * 1_I) == 1` AND full chunked pairwise cyclic-distance check, zero duplicates):
- `d4_108`: `d=4, M=108` (`M^(1/4)=3.223710`), `E_add=257,044`, `parseval_err=1.60e-16`
- `d5_367`: `d=5, M=367` (`M^(1/5)=3.257866`), `E_add=6,637,643`, `parseval_err=1.55e-16`
- `d6_1109`: `d=6, M=1109` (`M^(1/6)=3.217278`), `E_add=37,354,861`, `parseval_err=1.34e-16`
- `d7_3670`: `d=7, M=3670` (`M^(1/7)=3.230264`), `E_add=3,015,012,030`, `parseval_err=1.27e-16`
- `d7_3686`: `d=7, M=3686` (`M^(1/7)=3.232272`), `E_add=1,871,432,138`, `parseval_err=0.00e+00`

Every record also passes exact conjugate symmetry (`0.00e+00`), exact Lovász identity $\sum_{\chi} q(\chi)|\hat{x}(\chi)|^2 = 7^d/M$ (`<= 1.14e-15`), and exact box-Parseval identity $\sum_{\chi} w(\chi)|\hat{x}(\chi)|^2 = 7^d 2^d / M$ (`<= 6.21e-16`).

## Conventions
- $\hat{x}(\chi) = \frac{1}{|I|} \sum_{v \in I} e^{-2\pi i \chi \cdot v / q}$ so $\hat{x}(0) = 1$ and $\sum_{\chi \ne 0} |\hat{x}(\chi)|^2 = q^d/|I| - 1$.
- $b(\chi) = \#\{j : \chi_j \in \{3,4\}\}$ (for $q=7$; $\{2,3\}$ for $q=5$), the Lovász stop-band coordinate count.
- Pure uniform density on 3 consecutive residues in $\mathbb{Z}_7$ has amplitude $(1 + 2\cos(2\pi/7))/3 \approx 0.748993$.

## Key Non-DC Parseval Shares (`b = 0..d`) and Structural Readout

| Record | `b=0` | `b=1` | `b=2` | `b=3` | `b=4` | `b=5` | `b=6` | `b=7` | `max\|xhat\|` (`b`) | `b=1` rank (`τ=0.40`) | Top-1 3-consec | Full-`d` Bohr box (enr) | `b=0` supp vs $(5/7)^d$ | `E_add/(M^4/7^d)` / `E_add/rand_exact` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `d4_108` | 0.07250 | **0.63723** | 0.24467 | 0.04321 | 0.00239 | — | — | — | 0.682408 (`b=1`) | 4/4 | 0.8704 | 0.59259 (17.57×) | 3.59× | 4.5363 / 3.3035× |
| `d5_367` | 0.06058 | **0.53272** | 0.29977 | 0.08253 | 0.01455 | 0.00984 | — | — | 0.681036 (`b=1`) | 5/5 | 0.8638 | 0.47411 (32.79×) | 3.07× | 6.1495 / 4.9658× |
| `d6_1109` | 0.04435 | **0.38662** | 0.33952 | 0.16441 | 0.04999 | 0.01297 | 0.00213 | — | 0.527448 (`b=0`) | 6/6 | 0.7529 | 0.10009 (16.15×) | 2.99× | 2.9054 / 2.4464× |
| `d7_3670` | 0.01749 | 0.19675 | **0.43752** | 0.25011 | 0.07326 | 0.01705 | 0.00726 | 0.00054 | 0.711264 (`b=1`) | 7/7 | 0.8997 | 0.38828 (146.21×) | 5.42× | 13.6871 / 12.2077× |
| `d7_3686` | 0.02046 | 0.24186 | **0.42512** | 0.22670 | 0.06322 | 0.01530 | 0.00684 | 0.00049 | 0.692482 (`b=1`) | 7/7 | 0.8928 | 0.19805 (74.58×) | 4.64× | 8.3491 / 7.4537× |

## What Is Proved vs. Numerical vs. Killed
- **Proved / Exact arithmetic (on these 5 finite witnesses only):** Exact zero-conflict independence, exact duplicate-free sizes, exact additive energies `E_add`, exact $\mathbb{F}_7$-ranks (`d/d` for all five `b=1` bases within the first `d` conjugate pairs of `b=1`, with nonzero determinants mod 7: `3, 3, 2, 5, 2`), and exact 3-consecutive-coset counts.
- **Numerical (`float64`, error `<= 1.2e-15`):** Exact 4D–7D FFT magnitudes, `b=0..d` and Hamming-weight Parseval shares, `L4` masses, and calibration controls (`C5_d4_M25_nonlinear_keyed_flat` stays `max|xhat|=1.000000` with `b=0` share `0.0000`).
- **Notable diagnostics for Pod 3:**
  1. **`d6_1109` anomaly:** Global maximum non-DC mode is in `b=0` (`[2,5,2,5,0,5]`, `|xhat|=0.527448`, 3-consec `0.7529`), not `b=1` (whose max is `[0,0,0,0,3,0]`, `|xhat|=0.453678`, 3-consec `0.7051`), and its `E_add/(M^4/7^d)` drops to `2.9054` (vs `4.54–13.69` on the others). The same `b=0` family `[2,5,2,5,...]` appears across all five records (`d=4..7`), revealing recursive fiber lineage.
  2. **Strong `b=1 -> b=2,3` migration:** By `d=7`, `b=2` dominates Parseval mass (`43.75%` for `3670`, `42.51%` for `3686`) while `b=1` falls from `63.72%` (`d=4`) to `19.68%` (`d7_3670`) / `24.19%` (`d7_3686`).
  3. **All-stop-band `b=d` per-mode enrichment:** Despite tiny share (`0.00049–0.00984`), `b=d` is enriched `3.17×–5.17×` per mode relative to flat non-DC power in all four `d >= 5` records.
  4. **Exact disambiguation of `13.69x`:** On `d7_3670`, `E_add / (M^4/7^d) = 13.6871` (matching the Obstruction Map's `13.69x`), while relative to the exact odd-$q$ random expectation `E_add_rand_exact`, it is `12.2077×` (`7.4537×` on `d7_3686`).
- **Not solved / closed-bucket status:** Does **not** break Bucket 18 (Multi-Mode Bohr-Set Dichotomy), Bucket 9, Bucket 12, or Bucket 22; empirical record-code structure does not rule out hypothetical flat-spectrum independent sets at $(\vartheta - \varepsilon)^d$.
