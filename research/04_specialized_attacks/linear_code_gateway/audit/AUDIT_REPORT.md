# Independent Zero-Shared-Code Audit Report: `linear_code_gateway/`

**Verifier Script:** [`audit/verify_linear_gateway.py`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/audit/verify_linear_gateway.py)  
**Machine-Readable Output:** [`audit/audit_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/audit/audit_out.json)  
**Methodology:** Zero shared code (zero imports from `linear_ub/` or `linear_lb/`); all mathematical checks recomputed from scratch on CPU (`OMP_NUM_THREADS=8`, zero GPU usage, `3.07s` total runtime).

## Overall Verdict

| Audit Pillar | Status | Summary |
| :--- | :---: | :--- |
| **Track A (`linear_ub/`) Mathematical & JSON Audit** | **PASS** | All polynomial degrees, Genus-2 LPs, symmetric-orthogonal dual-cut LPs, and $H_5$ MacWilliams/Pless/Lovász checks verified identically against JSON outputs. |
| **Track B (`linear_lb/`) 100% Exact Matrix Audit** | **PASS** | All 6 saved matrices (`cal_5_3`, `cal_10_6`, `cal_12_7`, `best_13_8`, `best_18_11`, `best_23_14`) verified 100% exactly across ALL projective ternary vectors (up to `2,391,484`), exact `dual_dmin` (up to $r=9$), and exact Tutte/Oxley matroid connectivity. |
| **Workspace & Read-Only Hygiene Audit** | **PASS** | `0` `__pycache__`, `0` `.pyc`/binaries, `0` non-`.py` executables, `0` scratch files, `0` modified tracked files in `git status`. |
| **Report Prose Red-Team Findings** | **3 MINOR TYPOS** | Non-fatal transcription discrepancies in `REPORT_LINEAR_UB.md` (lines 50, 106) and `REPORT_LINEAR_LB.md` (line 57); all underlying JSON data files are exact. |

---

## 1. Track A (`linear_ub/`) Independent Recomputation

### 1A. Exact Minimum Polynomial Degree $D_{\min}(d)$ over $\mathbb{F}_p[x_1,\dots,x_d]/(x_j^p - x_j)$
Recomputed via completely unreduced Gaussian elimination over $\mathbb{F}_p$ (`F_5^{2,3}`, `F_7^{2,3}`) and Maschke-exact Reynolds-invariant Gaussian elimination (`F_7^4`, $|B_4 \times \mathbb{F}_7^\times| = 2304$, $\gcd(2304, 7) = 1$):

| Space | Method | Recomputed $D_{\min}(d)$ | `probeL1B_out.json` | Status |
| :---: | :--- | :---: | :---: | :---: |
| $\mathbb{F}_5^2$ | Unreduced exact over $\mathbb{F}_5$ | `4` | `4` | **PASS** |
| $\mathbb{F}_5^3$ | Unreduced exact over $\mathbb{F}_5$ | `4` | `4` | **PASS** |
| $\mathbb{F}_7^2$ | Unreduced exact over $\mathbb{F}_7$ | `6` | `6` | **PASS** |
| $\mathbb{F}_7^3$ | Unreduced exact over $\mathbb{F}_7$ | `12` | `12` | **PASS** |
| $\mathbb{F}_7^4$ | Maschke-exact Reynolds over $\mathbb{F}_7$ | `12` | `12` | **PASS** |

### 1B. Independent Genus-2 ($\mathrm{GL}_2(\mathbb{F}_p) \times B_3$) MacWilliams LP at $d=3$
Recomputed from scratch by partitioning all $p^6$ matrices in $\mathbb{F}_p^{2 \times 3}$ into exact $\mathrm{GL}_2(\mathbb{F}_p) \times B_3$ orbits, building $K^{(2)}$ directly from character sums, checking $(K^{(2)})^2 = p^6 I$, and solving uncoupled & coupled LPs:

| Space | Orbits (`adm`) | Relative $\|K^2 - p^6 I\|_\infty / p^6$ | Uncoupled $\sqrt{\mathrm{opt}}$ | Coupled $p^k$ Feasibility | Status |
| :---: | :---: | :---: | :---: | :--- | :---: |
| $\mathbb{F}_5^3$ | `11` (`3`) | `1.69e-14` | `5.00000000` | `5^1=5: True, 5^2=25: False` | **PASS** |
| $\mathbb{F}_7^3$ | `15` (`5`) | `2.96e-14` | `7.00000000` | `7^1=7: True, 7^2=49: False` | **PASS** |

- `probeL1A_out.json` is internally self-consistent across $\mathbb{F}_5^{2..4}$ (`5, 5, 25`) and $\mathbb{F}_7^{3..6}$ (`7, 49, 343, 700.560927`, with $\log_7(700.5609273328033)/6 = 0.5611668265786441$ matching JSON).

### 1C. Independent Symmetric-Orthogonal Dual-Hyperplane LP Spot-Checks
Recomputed $\mathbb{F}_7^\times \times B_d$ symmetric-orthogonal $U_{i,j} = \frac{K_{i,j}}{7^{d/2}} \sqrt{|\mathcal{O}_j|/|\mathcal{O}_i|}$ from scratch and solved base vs dual-cut ($\mathrm{wt}(w) \ge 3$) LPs:

| $d$ | Classes | $\|U U^T - I\|_\infty$ | Base `LP_lin` | Dual-Cut `LP_lin` ($\mathrm{wt} \ge 3$) | Ratio `cut/base` | Status |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `5` | `20` | `1.78e-15` | `343.000000` | `343.000000` | `1.00000000` | **PASS** |
| `13` | `190` | `4.33e-15` | `5,887,605.32` | `5,887,605.32` | `1.00000000` | **PASS** |

### 1D. Independent $H_5$ (`[5, 3]_7`) Verification (`probeL1C_out.json`)
- Parity-check matrix in `probeL1C_out.json`: $P_5 = \begin{pmatrix} 1 & 0 & 1 & 1 & 3 \\ 0 & 1 & 2 & 4 & 1 \end{pmatrix}$ has **32/32 distinct subset sums** in $\mathbb{F}_7^2$.
- Exact dual spectrum (`8` projective lines) and primal spectrum (`57` projective lines) match `probeL1C_out.json` identically.
- Exact Pless moments: **$P_1 = 35$**, **$P_2 = 155$**, primal weight-2 count `m_wt2 = 0`.
- Exact Lovász dual energy: **$E_{\mathrm{Lov}} = 0.171844485426$** (`|E_Lov - budget| < 1e-15`, `|E_Lov - json| < 1e-15`). **PASS**.

---

## 2. Track B (`linear_lb/`) 100% Exact Matrix Verification

Every saved JSON matrix in `linear_lb/` was verified from scratch with **zero sampling** across 100% of all $(3^k - 1)/2$ projective ternary vectors $\delta$, 100% exact `dual_dmin` over all $(7^r - 1)/6$ projective dual vectors (including $6{,}725{,}601$ vectors for $r=9$), exact $\mathbb{F}_7$-ranks of $P = [I_r \mid A]$ and $G = [-A^T \mid I_k]$ with $PG^T \equiv 0 \pmod 7$, and exact Tutte/Oxley matroid connectivity on $G_B(A)$:

| File | Code | $\mathrm{rk}(P), \mathrm{rk}(G)$ | Exact `dual_dmin` | Exact `n_bad` / Projective $\delta$'s | `min_bad_wt` (`delta_wt`) | `soft_energy` | Matroid Components | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| `cal_5_3.json` | `[5, 3]_7` | `2, 3` | `4` | `0 / 13` | `-1 (-1)` | `76` | `[[5, 3]]` (indecomp.) | **PASS** |
| `cal_10_6.json` | `[10, 6]_7` | `4, 6` | `5` | `0 / 364` | `-1 (-1)` | `693` | `[[10, 6]]` (indecomp.) | **PASS** |
| `cal_12_7.json` | `[12, 7]_7` | `5, 7` | `5` | `0 / 1,093` | `-1 (-1)` | `1,229` | `[[12, 7]]` (indecomp.) | **PASS** |
| `best_13_8.json` | `[13, 8]_7` | `5, 8` | `3` | `1 / 3,280` | `3 (2)` | `918` | `[[5, 3], [5, 3], [3, 2]]` | **PASS** |
| `best_18_11.json` | `[18, 11]_7` | `7, 11` | `4` | `1 / 88,573` | `2 (2)` | `2,255` | `[[8, 5], [5, 3], [5, 3]]` | **PASS** |
| `best_23_14.json` | `[23, 14]_7` | `9, 14` | `4` | `1 / 2,391,484` | `2 (2)` | `48,454` | `[[23, 14]]` (indecomp.) | **PASS** |

---

## 3. Red-Team Prose Discrepancies Found (Non-Fatal)

While every underlying JSON artifact and mathematical computation is verified 100% exact, adversarial cross-checking of the markdown prose reports surfaced three minor transcription typos:

1. **`REPORT_LINEAR_UB.md` line 106 ($H_5$ parity-check matrix typo):** Prints entry $(0, 4)$ as `2` (`[[1, 0, 1, 1, 2], [0, 1, 2, 4, 1]]`), which has only **30/32** distinct subset sums because $(1,0)+(1,2) = (0,1)+(2,1) = (2,2)$. The actual matrix stored in `probeL1C_out.json` (and `probeL1B_out.json`) has entry $(0, 4) = 3$ (`[[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]]`) and has **32/32** distinct subset sums.
2. **`REPORT_LINEAR_UB.md` line 50 ($\mathbb{F}_7^6$ Genus-2 coupled LP status & rate):** Lists `700.560927 (exact, 343: True)` and `G2 Coupled Rate = 0.561215`, whereas `probeL1A_out.json` records `genus2_coupled_status: "timeout_at_step_2_status_4"`, `pk_feasible: {"p^3=343": true, "p^4=2401": "status_4"}`, and `genus2_coupled_rate: 0.5611668265786441` (matching $\log_7(700.5609273328033)/6 = 0.561167$).
3. **`REPORT_LINEAR_LB.md` line 57 (`[13, 8]_7` table row):** Lists `Base 7^{k/d} = 3.311880` and `E_Lov = 1.0229`, whereas exact $7^{8/13} = 3.311771$ and $\vartheta(C_7)^{13}/7^8 = 1.023393$ (both recorded accurately in `best_13_8.json`).

---

## 4. Strict Workspace & Read-Only Hygiene Audit

| Hygiene Check | Observed | Expected | Status |
| :--- | :---: | :---: | :---: |
| `__pycache__` dirs in `linear_code_gateway/` | `0` | `0` | **PASS** |
| `.pyc` / `.pyo` / `.bin` / `.o` / `.so` / `.a` / `.out` in `linear_code_gateway/` | `0` | `0` | **PASS** |
| Non-`.py` executable files in `linear_code_gateway/` | `0` | `0` | **PASS** |
| Files in scratch dir (`.../scratch/`) | `0` | `0` | **PASS** |
| Modified tracked files (`git status --short --untracked-files=no`) | `0` | `0` | **PASS** |
