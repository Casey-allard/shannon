# Independent Zero-Shared-Code Audit Report: `linear_code_gateway_v2`

**Audit Scope:** `/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/`  
**Verifier Script:** [verify_gateway_v2.py](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/audit/verify_gateway_v2.py) (100% zero shared code; zero imports from `genus2_asymptotic/` or `w2_linear_forge/`)  
**Audit JSON:** [audit_v2_out.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/audit/audit_v2_out.json)  
**Environment:** CPU-only (`OMP_NUM_THREADS=8`, `OPENBLAS_NUM_THREADS=8`, zero GPU, `PYTHONDONTWRITEBYTECODE=1`, total runtime `1.594 s`)

---

## Overall Verdict

| Audit Pillar | Mathematical / Exactness Verdict | Report Prose Check | Hygiene |
| :--- | :---: | :---: | :---: |
| **Pillar 1: Track A (`genus2_asymptotic/`)** | **PASS** (100% exact match) | **222 / 223 PASS** (1 non-fatal prose typo flagged) | — |
| **Pillar 2: Track B (`w2_linear_forge/`)** | **PASS** (7 / 7 matrices 100% zero-sampling match) | **92 / 92 PASS** (0 discrepancies) | — |
| **Pillar 3: Workspace & Read-Only Hygiene** | — | — | **PASS** (0 violations) |

**Final Verdict:** **PASS** on all mathematical computations, exact JSON data, zero-sampling matrix certifications, and workspace hygiene, with **1 minor non-fatal prose typo** documented in `REPORT_GENUS2_ASYMPTOTIC.md` (line 92).

---

## Pillar 1: Track A (`genus2_asymptotic/`) Independent Recomputation & JSON Audit

### 1.1 From-Scratch Genus-2 Orbit, Krawtchouk Involution & LP Verification
Re-derived from scratch using independent $GL_2(\mathbb{F}_p) \times B_d$ canonicalization, vectorized exact $S_d$-permanent Krawtchouk construction, and SciPy HiGHS (`linprog`):

| Space | $n_{\mathrm{orb}}$ (Recomp / Ref) | $n_{\mathrm{adm}}$ (Recomp / Ref) | $\|K^2 - p^{2d}I\|_\infty / p^{2d}$ | $M_{\mathrm{unc}}$ (Abs Diff vs JSON) | $M_{\mathrm{cpl}}$ (Abs Diff vs JSON) | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{F}_5^3$ | `11` / `11` | `3` / `3` | `1.51e-14` | `5.00000000` (`0.00e+00`) | `5.00000000` (`0.00e+00`) | **PASS** |
| $\mathbb{F}_5^4$ | `27` / `27` | `7` / `7` | `6.16e-14` | `25.00000000` (`2.49e-14`) | `25.00000000` (`2.49e-14`) | **PASS** |
| $\mathbb{F}_5^5$ | `61` / `61` | `16` / `16` | — *(orbits check)* | — | — | **PASS** |
| $\mathbb{F}_7^3$ | `15` / `15` | `5` / `5` | `4.05e-14` | `7.00000000` (`2.13e-14`) | `7.00000000` (`2.13e-14`) | **PASS** |
| $\mathbb{F}_7^4$ | `51` / `51` | `19` / `19` | `3.23e-13` | `49.00000000` (`1.85e-13`) | `49.00000000` (`1.85e-13`) | **PASS** |
| $\mathbb{F}_7^5$ | `188` / `188` | `98` / `98` | — *(orbits check)* | — | — | **PASS** |

### 1.2 `probeA1_out.json` Integrity Audit ($\mathbb{F}_5^{2..6}$, $\mathbb{F}_7^{3..7}$)
- **Self-Test Gate:** 100% PASS across all involution and MacWilliams checks.
- **`status_4` Failures:** `0` across all `unc`, `coupled`, and `pk_details` solves on $\mathbb{F}_5^{2..6}$ and $\mathbb{F}_7^{3..7}$.
- **Worst Residuals (`G2_unc`):** `max_unc_p_viol = 1.384e-13`, `max_unc_d_viol = 4.817e-10`, `max_unc_gap = 8.205e-11`.
- **Rate & Ratio Consistency:** `max_rate_consistency_err = 1.11e-16`, `max_ratio_consistency_err = 0.00e+00`.

### 1.3 `probeA2_out.json` Analytic Quantities Recomputation
- **1D Lovász Primal Vector $a_1$ on $\mathbb{F}_7$:** Recomputed $a_1(x) = \frac{\cos(\pi/7)+\cos(6\pi x/7)}{1+\cos(\pi/7)}$ matches JSON to `1.17e-16`, $a_1(0) = 1$, $a_1(\pm 1) = 0$, $\sum a_1 = \vartheta(C_7) = 3.317667207394$.
- **Exact 1D DFT $\widehat{a_1}$:** Matches JSON to `3.28e-15`; exact vanishing frequencies are `[1, 2, 5, 6]` (i.e., $\widehat{a_1}(\pm 1) = \widehat{a_1}(\pm 2) = 0$), with $\widehat{a_1}(0) = 3.317667207394$ and $\widehat{a_1}(\pm 3) = 1.841166396303$.
- **All 24 Bad Slices $(\ell, s) \in \mathbb{P}^1(\mathbb{F}_7) \times \{1, 2, 3\}$:**
  - All 24 masses $\mu_{\ell, s}$ match JSON to `1.78e-15`; all 2D Fourier extrema (`max_abs_hat_b`, `min_hat_b`, `max_abs_hat_b_on_zero_P2hat`) match JSON to `<= 1.11e-14`.
  - $\max_{\ell, s} \mu_{\ell, s} = 8.638792264297$ (achieved at $\ell = (1, 0), s = 2$), ratio $\max \mu / \vartheta(C_7)^2 = 0.784851315348 < 1$.
- **$b = 1$ Single-Term Kronecker Dual LP over $S_{\max}$ ($|S_{\max}| = 16$):**
  - Independent HiGHS solve gives $h_1^*(0) = 11.006915699018 = \vartheta(C_7)^2$, $\sqrt{h_1^*(0)} = 3.317667207394 = \vartheta(C_7)$ (`gap = 0.00e+00`).

### 1.4 Discrepancy Flagged in `REPORT_GENUS2_ASYMPTOTIC.md`
Out of **223** numerical values checked against `probeA1_out.json` and `probeA2_out.json`, **222 passed** and **1 non-fatal prose typo** was found:
- **[REPORT_GENUS2_ASYMPTOTIC.md:92](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/genus2_asymptotic/REPORT_GENUS2_ASYMPTOTIC.md#L92):**
  - **Claimed in prose:** `(maximum pairwise intersection ratio across distinct lines: 0.236569)`
  - **Actual (JSON & first-principles recomputation):** `0.615992` (`probeA2_out.json` has `"max_pairwise_ratio_to_theta2": 0.615991587203247`, $\mu = 6.780167471651$, achieved by $\ell_1 = (1, 0), s_1 = 2$ and $\ell_2 = (0, 1), s_2 = 2$, where $(1 + 2a_1(2))^2 / \vartheta(C_7)^2 = 0.615991587$; for same-line distinct-$s$ pairs the max ratio is `0.301417`).
  - **Impact:** Prose-only typo (does not affect `probeA2_out.json`, any LP result, or any theorem).

---

## Pillar 2: Track B (`w2_linear_forge/`) 100% Zero-Sampling Exact Matrix Audit

All **7** saved matrices were verified from scratch over **100%** of $(3^k - 1)/2$ projective ternary deltas and **100%** of $(7^r - 1)/6$ projective dual vectors (ZERO sampling):

| Matrix JSON | $[d, k]_7$ | $\mathrm{rk}(P), \mathrm{rk}(G)$ | $P G^T \equiv 0$ | `w1 / w2` | `n_bad` / Proj. Checked | `min_bad_wt` (`delta_wt`) | `dual_dmin` (Proj. Checked) | Matroid Components | Indecomp. | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :---: |
| `cal_w2_5_3.json` | $[5, 3]_7$ | `2, 3` | `True` | `0 / 0` | `0` / `13` | `-1` (`-1`) | `4` (`8`) | `[[5, 3]]` | `True` | **PASS** |
| `cal_w2_10_6.json` | $[10, 6]_7$ | `4, 6` | `True` | `0 / 0` | `0` / `364` | `-1` (`-1`) | `4` (`400`) | `[[10, 6]]` | `True` | **PASS** |
| `cal_w2_12_7.json` | $[12, 7]_7$ | `5, 7` | `True` | `0 / 0` | `0` / `1,093` | `-1` (`-1`) | `5` (`2,801`) | `[[12, 7]]` | `True` | **PASS** |
| `cal_w2_15_9.json` | $[15, 9]_7$ | `6, 9` | `True` | `0 / 0` | `0` / `9,841` | `-1` (`-1`) | `4` (`19,608`) | `[[15, 9]]` | `True` | **PASS** |
| `best_w2_13_8.json` | $[13, 8]_7$ | `5, 8` | `True` | `0 / 0` | `1` / `3,280` | `3` (`3`) | `4` (`2,801`) | `[[8, 5], [5, 3]]` | `False` | **PASS** |
| `best_w2_18_11.json` | $[18, 11]_7$ | `7, 11` | `True` | `0 / 0` | `1` / `88,573` | `3` (`3`) | `4` (`137,257`) | `[[8, 5], [5, 3], [5, 3]]` | `False` | **PASS** |
| `best_w2_23_14.json` | $[23, 14]_7$ | `9, 14` | `True` | `0 / 0` | `7` / `2,391,484` | `3` (`3`) | `4` (`6,725,601`) | `[[23, 14]]` | `True` | **PASS** |

- All `bad_delta_wt_hist`, `base`, `E_Lov`, and `w2_forge_out.json` summary fields match identically (`0` mismatches).
- **Report Prose Check (`REPORT_W2_FORGE.md`):** **92 / 92** numerical claims match `w2_forge_out.json` and the 7 individual matrix JSONs with **0 discrepancies**.

---

## Pillar 3: Strict Workspace & Read-Only Hygiene Audit

- `__pycache__` directories in `linear_code_gateway_v2/`: **`0`** (PASS)
- `.pyc`/`.pyo`/`.bin`/`.o`/`.so`/`.a`/`.out` or non-`.py` executable files in `linear_code_gateway_v2/`: **`0`** (PASS)
- Leftover files in `/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch/`: **`0`** (PASS)
- Modified tracked files in `/home/callard/shannon/` (`git status --short --untracked-files=no`): **`0`** (PASS)
