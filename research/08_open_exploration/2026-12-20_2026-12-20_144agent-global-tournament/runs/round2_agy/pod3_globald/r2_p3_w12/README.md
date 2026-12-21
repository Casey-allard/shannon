# `r2_p3_w12` — Dual Certificate Extractor & Independent Eig Verifier

**Pod:** `pod3_globald`  
**Status:** `numerical` (`is_candidate: false`, `gate_passed: false` — independent verification infrastructure & extracted dual certificates; no asymptotic $\Theta(C_7)$ claim).  
**Closest obstruction buckets:** Buckets **25, 27** (`MASTER_OBSTRUCTION_MAP_2026-12-20.md`).

> **Scope note:** At run time, sibling `d=4` $C_7^{\boxtimes 4}$ workers (`r2_p3_w07`–`w11`, `w13`) had not yet written solved dual certificates. This deliverable therefore extracts and independently verifies explicit dual matrix blocks $Z_i \succeq 0$ and unscaled multipliers $(y, \lambda)$ from Pod 3's completed `d=4` $C_5^{\boxtimes 4}$ (`r2_p3_w06`) and `d=2,3` $C_7^{\boxtimes d}$ (`r2_p3_w05`) Terwilliger SDPs, and provides a standalone CLI verifier ready for incoming `d=4` $C_7^{\boxtimes 4}$ `.npz` bundles.

---

## 1. Zero-Shared-Solver-Code Architecture

- **[`dual_verifier.py`](dual_verifier.py):** Standalone verifier & CLI. AST-audited (`ast_isolation_audit.passed = true`, `0` violations); imports **only** `['__future__', 'argparse', 'ast', 'decimal', 'json', 'math', 'numpy', 'pathlib', 'scipy.linalg', 'scipy.sparse', 'typing']`. Zero `cvxpy`, `clarabel`, `scs`, `scipy.optimize`, or Pod 3 module imports.
  - Checks symmetry (`max |Z_i - Z_i^T| <= 1e-12`), dual PSD feasibility (`min_eig(Z_i) >= -1e-10`) via `numpy.linalg.eigvalsh`, `scipy.linalg.eigh(..., driver="evr")`, and **Cholesky factorization** (`Z_i` strict PD and `Z_i + 1e-10 I` shifted PD), plus Gershgorin lower bound reporting.
  - Checks dual nonnegativity (`min(lam) >= -1e-10`), **unscaled direct Frobenius stationarity** (`||c - A_eq^T y - A_ub^T lam + sum_i B_i^*(Z_i)||_inf <= 1e-8` for `max`, with mirrored signs and affine `C_i` support for `min`), 50-digit `Decimal` objective cross-check, weak-duality sign check, complementary slackness, primal feasibility, and `primal_dual_gap <= 1e-8`.
  - Computes row-scale ratio and dual cancellation ratio to flag `p6_w03`-style ill-conditioned fake-optimal LMIs.
- **[`script.py`](script.py):** Extraction & test harness (loads `r2_p3_w06` / `r2_p3_w05` problem definitions dynamically, solves with `clarabel 0.11.1`, unscales multipliers `y = z_eq / enrm`, `lam = z_ub / unrm`, converts `svec -> sym` with `1/sqrt(2)` off-diagonals, writes `.npz` bundles under `certificates/`, then invokes `dual_verifier.py` independently).

---

## 2. Verification Summary (Exact vs. Numerical vs. Flagged)

### A. AST Isolation & Synthetic Adversarial Tests (`14/14` + `3/3` PASS)
- **AST audit:** `PASS` (`0` forbidden imports).
- **Synthetic suite (`14/14` PASS):** exact analytic `max` & affine `min` SDPs, random `CLARABEL` affine `max`/`min` SDPs, wrong `svec` factor (`1.0` instead of `1/sqrt(2)`), `min_eig = -2e-10` (reject), `p6_w03` SCS fake-optimal `min_eig = -1.742e-9` (reject), `min_eig = -5e-11` (accept above `-1e-10`), asymmetric `Z` (`1e-8` skew, reject), perturbed `y` (`+1e-6`, reject), sign-flipped `y` (reject), negative `lam = -1e-7` (reject), suboptimal primal gap `5e-7` (reject), and `1e-6` row-scaling disparity trap (reject).
- **Real-certificate mutation & CLI suite (`3/3` PASS):** mutated `c5_d4_vartheta3_size` `Z[0]` (`min_eig = -1.976e-10`, rejected), dropped `1/sqrt(2)` `svec` factor (`stat_linf = 0.9348`, rejected), and standalone CLI subprocess check on `certificates/c5_d4_vartheta3_size.npz` (`returncode = 0`, `verified = true`).

### B. Extracted Real Pod 3 Dual Certificates (`78/78` Strict PD Blocks)

Default strict thresholds: `min_dual_eig >= -1e-10`, `gap <= 1e-8`, **absolute** `stat_linf <= 1e-8`, `eq_res <= 1e-8`, `ineq_viol <= 1e-8`.

| Certificate (file) | Status (`clarabel`) | Blocks (`max dim`) | Strict PD | Primal | Dual | Gap | `min_eig(Z_i)` | `stat_linf` (`rel`) | Full unpruned `eq`/`ub` | Verified |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `c5_d4_boolean_phi4` (`1.6M`) | `AlmostSolved` | `16` (`16`) | `16/16` | `1.000000000003` | `1.000000050721` | `5.072e-8` | `+7.665e-11` | `8.624e-9` (`8.624e-9`) | `2.29e-10 / 9.18e-11` | **FAIL** (`gap > 1e-8`) |
| **`c5_d4_fractional_phi4`** (`3.8M`) | `AlmostSolved` | `16` (`20`) | `16/16` | `1.000000000067` | `1.000000004789` | **`4.722e-9`** | **`+7.724e-12`** | **`2.052e-9`** (`2.052e-9`) | `4.05e-10 / 1.60e-10` | **PASS** |
| **`c5_d4_vartheta3_size`** (`1.6M`) | `AlmostSolved` | `16` (`16`) | `16/16` | `25.000000000028` | `25.000000001521` | **`1.493e-9`** | **`+2.379e-12`** | **`4.245e-10`** (`4.422e-12`) | `4.05e-11 / 3.32e-10` | **PASS** |
| **`c7_d2_theta3`** (`84K`, no scalar ineqs) | `Solved` | `10` (`12`) | `10/10` | `10.260282702010` | `10.260282702026` | **`1.596e-11`** | **`+1.577e-11`** | **`1.876e-9`** (`3.829e-11`) | — | **PASS** |
| `c7_d3_theta3` (`40K` duals, no scalar ineqs) | `AlmostSolved` | `20` (`30`) | `20/20` | `35.127307801499` | `35.127307799543` | `1.956e-9` | `+8.803e-10` | `6.987e-7` (`2.037e-9`) | — | **FAIL** (abs `stat > 1e-8`) |

Notes:
- **Exact caveat on `c7_d2_theta3` and `c7_d3_theta3`:** Both omit scalar triangle inequalities; `c7_d2_theta3 = 10.260283` is therefore `+0.001000` above `r2_p3_w05`'s scalar-cut `10.259283`, while `c7_d3_theta3 = 35.127307801` reproduces `r2_p3_w05`'s no-scalar `C_7^3*` to all 12 digits (`min_eig = +8.803e-10`, `rel_stat = 2.037e-9`). Because `c_max = N = 343`, its **unscaled** `stat_linf = 6.987e-7` exceeds `1e-8` (and `weak_dual_slack = -1.956e-9`, within `gap_tol`), which `dual_verifier.py` honestly flags unless `--relative-stat` is passed.
- **Exact numerical note:** All 78/78 real dual blocks pass unshifted `np.linalg.cholesky(Z_i)` (`sym_err = 0.0`, `dsyevd`/`dsyevr` agreement `0.0`). Verification is floating-point numerical (not interval arithmetic or Lean-certified).
- **Bug caught during development:** Synthetic test `03_random_clarabel_max_valid` immediately caught a sign error on the affine constant term (`+sum <C_i, Z_i>` vs `-sum <C_i, Z_i>`) in `dual_verifier.py`'s `sense="max"` branch (`gap = 1.610`), fixed before the real extraction run.

---

## 3. Epistemic Classification & Reproduction

- **Proved / exact:** None (no Lean or rational-arithmetic theorem claimed).
- **Numerical (verified):** `dual_verifier.py` AST isolation, `14/14` synthetic tests, `3/3` real mutation/CLI tests, `3/5` real Terwilliger dual certificates passing every strict unscaled threshold (`c5_d4_fractional_phi4`, `c5_d4_vartheta3_size`, `c7_d2_theta3`), and `78/78` real dual blocks strictly PD under unshifted Cholesky.
- **Flagged (not suppressed):** `c5_d4_boolean_phi4` (`gap = 5.072e-8 > 1e-8`) and `c7_d3_theta3` (abs `stat_linf = 6.987e-7 > 1e-8`, `rel_stat = 2.037e-9`).
- **Not claimed:** No `d=4` $C_7^{\boxtimes 4}$ certificate yet (none existed in `pod3_globald` at run time) and no $\Theta(C_7)$ bound.

```bash
# Re-run full extraction + synthetic + independent verification suite (126.7s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w12/script.py

# Independently verify any saved certificate bundle (zero solver imports)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w12/dual_verifier.py \
  --cert research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w12/certificates/c5_d4_vartheta3_size.npz
```
