# p4_w17 — Counterexample Builder: Extreme $B_0$-Leakage & $S_3$

**Pod:** `pod4_witness`  
**Role:** Build exact zero-conflict independent sets in $C_7^{\boxtimes 4}$ and $C_7^{\boxtimes 5}$ maximizing/minimizing $B_0$-leakage mass ($\beta_0$), $S_3$ phase efficiency ($\operatorname{eff}_{\text{ndc}}, \operatorname{eff}_{B_{\ge 1}}$), $B_0$-leakage convolution phase ratio (`leak_ph`), and signed/real-space 3-body bispectra (3-AP & Fano–Galois) to stress-test Bucket 22 repairs and signed bispectrum conjectures.  
**Type:** Witness / counterexample builder (`is_candidate: false`, `gate_passed: false`).

## Files
- [script.py](script.py) — self-contained builder & exact verifier (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`, ~37.5s).
- [output.json](output.json) — 46 verified witness vertex sets, calibration controls (`C_5^2`, nonlinear keyed-flat `C_5^4`, `C_7^1`, `C_7^2` orbits, `C_7^3` $M=33$), 5 staged records (`d=4..7`), exhaustive linear classifications, `I_2^k` scaling table, and exact signed Fourier bispectrum decompositions on key $d=4$ witnesses.
- [submission.json](submission.json) — tournament record matching `SUBMISSION_TEMPLATE.json`.

## Definitions
For an independent set $I \subseteq \mathbb{Z}_7^d$ ($M = |I|$, $N = 7^d$), $x = 1_I$, $\hat{x}(\chi) = \sum_v x(v) e^{-2\pi i \chi\cdot v / 7}$, $b(\chi) = |\{j : \chi_j \in \{3,4\}\}|$, $B_0 = \{b=0\}$, $B_{\ge 1} = \{b \ge 1\}$:
- $\beta_0(I) = \frac{\sum_{\chi \in B_0 \setminus \{0\}} |\hat{x}(\chi)|^2}{7^d M - M^2}$ (non-principal $B_0$ Parseval mass share).
- $\operatorname{eff}_{\text{ndc}} = S_3 / S_{3,\text{abs}}$ with exact $S_3 = M(7^d - M)(7^d - 2M)$; $\operatorname{eff}_{B_{\ge 1}} = S_3^{(B_{\ge 1})} / S_{3,\text{abs}}^{(B_{\ge 1})}$.
- $\operatorname{leak}_{\text{ph}} = \frac{\sum_{B_0\setminus\{0\}} |(\hat{x}_{B_{\ge 1}} * \hat{x}_{B_{\ge 1}})(\chi)|}{\sum_{B_0\setminus\{0\}} (|\hat{x}_{B_{\ge 1}}| * |\hat{x}_{B_{\ge 1}}|)(\chi)}$.
- Exact integer 3-AP ($x+y \equiv 2z \pmod 7$) and Fano–Galois ($x+2y+4z \equiv 0 \pmod 7$) normalized by $M^3 / 7^d$.

Every witness in `output.json` passes exact integer zero-conflict verification (cyclic $L_\infty \ge 2$), Parseval error `< 1e-10`, $S_3$ closed-form error `< 1e-8`, convolution identity `conv(0)` error `< 1e-9`, and the exact Lovász $\beta_0$ sandwich.

## Summary of Results

### 1. Proved / Exact Arithmetic Results
- **Exact Lovász $\beta_0$ sandwich (`proved (written proof)`):** Using $N(e_{\text{Lov}}) = I + e_{\text{Lov}} A_{C_7}$ with eigenvalues $\lambda_0 = 7/\vartheta \approx 2.109916$, $\lambda_1 \approx 1.692021$, $\lambda_2 \approx 0.753020$, $\lambda_3 = 0$:
  $$\frac{7^d M - (7/\vartheta)^d M^2}{\lambda_0^{d-1}\lambda_1(7^d M - M^2)} \le \beta_0(I) \le \frac{7^d M - (7/\vartheta)^d M^2}{\lambda_2^d(7^d M - M^2)}.$$
  This forces $\beta_0(I) > 0$ for all $1 \le M < \vartheta(C_7)^d$ (since $\vartheta(C_7)^d \notin \mathbb{Q}$), but at $d=4, M=108$ the lower bound is only `0.007152` (vs $(3/7)^4 = 0.033736$) and at $d=5, M=367$ only `0.002650` (vs $(3/7)^5 = 0.014458$).
- **Exhaustive linear-code classification (`computer-assisted (exact arithmetic)`):**
  - $C_7^{\boxtimes 4}$, $k=2$ ($M=49$): **1,112** linear independent sets; exact numerator histogram over $48$ is `{8: 256, 10: 544, 12: 288, 16: 24}`, so $\beta_0 \in [1/6, 1/3]$.
  - $C_7^{\boxtimes 5}$, $k=3$ ($M=343$): **1,920** linear independent sets; **all 1,920** have exact $\beta_0 = 6/48 = 1/8 = 0.125$, $\operatorname{eff}_{\text{ndc}} = \operatorname{eff}_{B_{\ge 1}} = \operatorname{leak}_{\text{ph}} = 1.0$, `AP_ratio = Fano_ratio = 49.0`.
- **Product scaling of $I_2^k$ (`computer-assisted (exact arithmetic)`):** Optimal $M=10$ orbit `cal_C7_2_10_orb0` has $\beta_0 = 0.084752$, $b_{0,\text{all}}/NM = 0.271537$ (per-dim rate $\sqrt{0.271537} = 0.521092$). Its strong powers give:
  - $d=2, M=10$: $\beta_0 = 0.084752 < (3/7)^2 = 0.183673$
  - $d=4, M=100$: $\beta_0 = 0.033477 < (3/7)^4 = 0.033736$
  - $d=6, M=1000$: $\beta_0 = 0.011620 > (3/7)^6 = 0.006196$
  - $d=8, M=10000$: $\beta_0 = 0.003708 > (3/7)^8 = 0.001138$

### 2. Refuted / Killed Bucket 22 & Bispectrum Conjectures (`numerical` / exact verified witnesses)
- **Killed `beta_0(I) >= (3/7)^d` at $d=4$ (even at $M=100 = 92.6\%$ of record $108$):** `d4_prod_100_min_b0` ($M=100$) achieves `beta_0 = 0.033477486 < 0.033735943` (2.17× below `staged_d4_108` = `0.072497`).
- **Killed `beta_0(I) <= (5/7)^d` for general independent sets:** `d4_sa_max_beta0_free` ($M=20$) hits `0.387871` (vs `(5/7)^4 = 0.260308` and linear max `1/3`); `d5_sa_max_beta0_free` ($M=20$) hits `0.203268` (vs `(5/7)^5 = 0.185934`).
- **Killed high-density `beta_0` and `eff` rigidity around staged records:**
  - $d=4$: `beta_0` spans `[0.033477, 0.387871]` (`[0.033477, 0.158436]` for $M \ge 90$; `[0.070582, 0.079154]` at exact $M=108$).
  - $d=5$: `beta_0` spans `[0.020800, 0.203268]` (`[0.020800, 0.125000]` for $M \ge 300$, with `d5_lin343_max_eff_high_b0` at $M=343$ reaching `2.06×` `staged_d5_367`).
  - `eff_ndc` drops to `0.143859` ($d=4, M=91$, `2.29×` below `staged_d4_108`), `0.088230` ($d=5, M=268$, `2.53×` below `staged_d5_367`), and `0.101212` ($d=5, M=300$); `eff_b1` drops to `0.168478` ($d=4, M=85$) and `0.099607` ($d=5, M=268$), while exact $d=4$ signed bispectrum positivity `b1_pos_frac` drops from `1.0` (linear) and `0.75352` (`staged_d4_108`) down to `0.63075` (`d4_sa_min_eff_b1_free`, `M=85`).
  - `leak_ph` drops to `0.038204` ($d=4, M=91$) and `0.024192` ($d=5, M=330$, `d5_prod_330_I2xI3`).
- **Killed `AP_ratio >= 1` and `Fano_ratio >= 1` at high density:**
  - $d=4$: `d4_sa_min_AP_M90` ($M=90$) gives `AP_ratio = 0.546730`; `d4_prod_81` ($M=81$) gives `Fano_ratio = 0.365950`; `d4_sa_min_Fano_M90` ($M=90$) gives `Fano_ratio = 0.543436`.
  - $d=5$: `d5_sa_min_AP_M280` ($M=285$) gives `AP_ratio = 0.985225`; `d5_prod_243` ($M=243$) gives `Fano_ratio = 0.284628`; `d5_sa_min_Fano_M280` ($M=283$) gives `Fano_ratio = 0.634753`; `d5_prod_324` ($M=324$) gives `Fano_ratio = 0.818306`.

### 3. Survived This Finite Search (Not Refuted)
- `S_3^{(B_{\ge 1})} > 0` held across all 46 constructed $d=4,5$ witnesses (min `S3_b1_frac = 0.264848` at $d=4, M=20$ and `0.504326` at $d=5, M=20$; $C_7^1$ achieves `0.0` identically).
- `beta_0(I) >= (3/7)^d` was NOT broken at $d=5$ in this search (`min = 0.020800` at $M=300$ vs `(3/7)^5 = 0.014458`), nor at exact record sizes `M=108` (`min = 0.070582`) or `M=367` (`min = 0.060389`).
- `eff_ndc >= (3/7)^d` was NOT broken at $d=4$ (`min = 0.143859` vs `0.033736`) or $d=5$ (`min = 0.088230` vs `0.014458`).

## Closest Closed Buckets
- **Bucket 22** (Naive 3-point $S_3$-efficiency & macroscopic $B_0$-leakage) — confirmed killed and further bounded by counterexamples.
- **Bucket 12** ($U^2$ Cauchy–Schwarz additive energy) and **Bucket 18** (multi-mode Bohr dichotomy) — adjacent context (note `d5_lin343_max_eff_high_b0` achieves `eff = 1.0` and `beta_0 = 0.125` at `M=343`).
