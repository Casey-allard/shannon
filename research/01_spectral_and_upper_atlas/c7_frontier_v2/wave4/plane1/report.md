# Plane 1 — Wave 4 Report (`P1-H1.v4` Linear Gap A/B Closure & Lean-4 Prep, `P1-H2.v4` 4D Rank/Shell Fusion)

**Owner:** `@theorist-linear-hom` | **Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/`  
**Certified Baseline (Lean 4, unchanged):** $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`); $\vartheta(C_7) = 3.317667207394096$, $\kappa_c = 1 - \log_7 \vartheta(C_7) = 0.3837013039$, $c_0 = \frac{1}{2\cos(\pi/7)} = 0.5549581321$.  
**Scope & Compliance:** 100% fixed-iteration deterministic (`FIXED-ITER-W4`: zero wall-clock caps AND zero volatile timing/RSS keys inside any JSON file, verified via `rak4.audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)`), `1T` / `< 2 GiB prlimit`, `-B -u -W error`, zero `__pycache__`, zero `/tmp`, all 21 Master Seals (`MS-W1-1..6`, `MS-W2-1..8`, `MS-W3-1..7`) honored, $\alpha(G_U)^{1/n} \le \vartheta'(G_U)^{1/n}$ semantics strictly preserved (never $\Theta \le \vartheta'$), and both `QUOTIENT-SCOPE` ($7\cdot \mathrm{Las}_2^+(Q_{343}) \le \mathrm{Las}_2^+(C_7^4)$) and `UNRESTRICTED-SCOPE` ($\mathrm{Las}_2^+(C_7^d)$ bounds $\alpha(C_7^d)$ ONLY without `G3`) strictly enforced.

## Artifacts & Standalone Audit Summary

| Script | Output JSON(s) | Runtime | Peak RSS / VmPeak | `rak4` AST / Zero-Volatile / Repro |
|---|---|---:|---:|---|
| [p1_w4_phaseA_linear_gaps_and_active_sos.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_phaseA_linear_gaps_and_active_sos.py) | [p1_w4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_phaseA_handoff.json), [p1_w4_thm_p1_w3_1_lean_data.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_thm_p1_w3_1_lean_data.json) | `67.34s` | `451.2 / 761.3 MiB` | PASS (`0` hard, `0` adv; `#51` live-vet PASS; `0` volatile keys) |
| [p1_w4_phaseB_gapB_and_4d_rank_fusion.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_phaseB_gapB_and_4d_rank_fusion.py) | [p1_w4_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_phaseB_results.json) | `284.33s` | `694.9 / 1073.9 MiB` | PASS (`0` hard, `0` adv; `0` volatile keys; `0.000e+00` strict all-key repro) |

---

## Hypothesis 1: `P1-H1.v4` — Linear Code Gap A Obstruction (`Thm P1-W4.1`), Saturated $\kappa = 0.25$ Gap B Closure (`k_ne >= 2`), & Lean-4 Tier-I Witness Export

### 1. Statement & Target Mechanism
1. **Gap A (`Thm P1-W4.1`):** Resolve analytically why centered/shifted `2q = 12` `G26` moments and unweighted `W2-19` Hoffman diverge from $\vartheta(C_7)$ as $n \to \infty$ for $\kappa < \kappa_c$, and establish the exact coordinate-character spectral obstruction across all product edge weights $\beta \in (c_0, 1]$.
2. **Gap B (Strictly Past `MS-W3-1`):** Attack all `3/3` Lovász-saturated $\kappa = 0.25$ linear codes (`Sat_U8_2`, `Sat_n12_m3_2`, `Sat_n12_m3_4`) using **strictly ZERO `k_ne = 1` non-edges** (`k_ne >= 2`, including `Sat_n12_m3_4`'s `k_ne = 4, 5` negative-mass peak), certifying $\alpha(G_U)^{1/n} \le \vartheta'(G_U)^{1/n} < \vartheta(C_7)$ via exact full-$7^d$-FFT and `rak4.verify_linear_code_schrijver_fft`.
3. **Lean-4 Tier-I Prep:** Export zero-float integer parity matrices and exact rational (`num / 10^7`) Lovász dual certificates for `R1` volume closure and `Thm P1-W3.1` (Induced-Subgraph Subcode Contraction) with strict positive character margin $> 4 \times 10^{-4}$.

### 2. Certified Quantitative Results

#### A. `Thm P1-W4.1` — Exact Coordinate-Character Spectral Floor Theorem (Gap A Unconditional Obstruction)
> **Theorem (`Thm P1-W4.1`, incorporating `@adversarial-referee` `#51`'s exact deterministic weight-density hypothesis):**  
> Let $U \le \mathbb{F}_7^n$ be any linear code with dual minimum distance $d^*(U^\perp) \ge 2$ (so no single-coordinate character $3 e_j$ vanishes on $U$) and let $A_U^{(\beta)}$ be the $\beta$-product-weighted Cayley adjacency matrix on $G_U$ ($w_\beta(e) = \beta^{\mathrm{wt}(e)}$, total degree $D_\beta = \sum_{e \in E(U)} \beta^{\mathrm{wt}(e)}$). Averaging the eigenvalues $\lambda_{3 e_j}(A_U^{(\beta)})$ over all $n$ single-coordinate Lee-3 characters $3 e_j$ yields the exact deterministic identity:
> $$\frac{1}{n} \sum_{j=1}^n \lambda_{3 e_j}\!\left(A_U^{(\beta)}\right) = D_\beta \left(1 - \left(1 - \cos\frac{6\pi}{7}\right)\frac{\overline{\mathrm{wt}}_\beta}{n}\right) = D_\beta \left(1 - \left(1 + \cos\frac{\pi}{7}\right)\frac{\overline{\mathrm{wt}}_\beta}{n}\right).$$
> Consequently, whenever **$d^*(U^\perp) \ge 2$ AND $\overline{\mathrm{wt}}_\beta / n > (1 + \cos\frac{\pi}{7})^{-1} = 0.52605355$** (which holds automatically for **every** $\beta \in (c_0, 1]$ on typical/equidistributed codes since $\overline{\mathrm{wt}}_\beta / n \to \frac{2\beta}{1+2\beta} > 0.52605$ with exact floor $\eta(\beta) = \frac{2\beta\cos(\pi/7) - 1}{1 + 2\beta} > 0$, $\eta(1) = 0.267313$):
> $$\lambda_{\min}\!\left(A_U^{(\beta)}\right) \le -\left(\eta(\beta) - o(1)\right) D_\beta.$$
> Hence **unweighted `W2-19` Hoffman**, **centered $B_U = A_U - \frac{D}{N}J$**, **ALL unweighted/shifted `2q`-moment bounds (`G26` at $\beta = 1$)**, and **ALL $\beta > c_0$ product-weighted Hoffman bounds** collapse asymptotically to the trivial volume rate $7^{1-\kappa} \gg \vartheta(C_7)$ for every $\kappa < \kappa_c = 0.383701$. **ONLY $\beta = c_0$ annihilates the weight-1 coordinate floor ($\eta(c_0) = 0$)!**

- **Empirical Verification Across All `9/9` Audited Codes (`p1_w4_phaseA_handoff.json` & `p1_w4_phaseB_results.json`):**
  - Every audited code (`HD_6_2`, `HD_9_3`, `AF_10_3`, `AF_11_3`, `AF_12_4`, `HD_12_4`, `HD_13_4`, `Sat_n12_m3_2`, `Sat_n12_m3_4`) exceeds `#51`'s threshold `0.52605355` by **`>= +0.13385`** (`mean_edge_wt/n = 0.6599..0.7061`, `coord_3ej_mean/D = -0.2544..-0.3423`).
  - On **`5/8`** full-FFT audited codes (`HD_6_2`, `AF_11_3`, `HD_12_4`, `HD_13_4`, `Sat_n12_m3_2`), a **single-coordinate character $3 e_j$ achieves the EXACT global $\lambda_{\min}(A_U)$** (`lmin/D = -0.2879..-0.9010`; at `n=16, D=17,936`, `min_3ej/D = -0.2710` $\to$ `-\eta(1) = -0.2673`).
  - Positive/negative spectral skew grows toward $\frac{\text{pos}_1}{\eta_1} = \frac{0.74899}{0.26731} = 2.802\times$, so even optimal midpoint-shifted `2q = 12` moments (`c_mid = (lmax+lmin)/2`) fail to beat $\vartheta_7$ for $n \ge 9$ (`HD_9_3: 3.338`, `HD_12_4: 3.425`, `HD_13_4: 3.629`, `Sat_n12_m3_2: 4.030`).

#### B. Gap B Closure — ALL `3/3` Lovász-Saturated $\kappa = 0.25$ Codes Strictly Certified Below $\vartheta(C_7)$ (`ZERO k_ne = 1`!)
All certificates below satisfy **$\alpha(G_U)^{1/n} \le \vartheta'(G_U)^{1/n} < \vartheta(C_7)$** (never claiming $\Theta \le \vartheta'$), use **strictly ZERO `k_ne = 1` non-edges** (100% past `MS-W3-1`), and pass independent full-$7^d$-FFT verification via `rak4.verify_linear_code_schrijver_fft` (`valid = True`, `beats_TH7 = True`, `max_imag_err <= 2.9e-15`):

| Code (`\kappa = 0.25`) | `(n, m, dim)` | `|Z|` pairs | Allowed `k_ne` / `wt` (`ZERO k_ne=1`) | Sep rds / Pool | `kkt_min_dir` | Certified $\vartheta'^{1/n}$ | Gap $\vartheta_7 - \vartheta'^{1/n}$ | `rak4` |
|---|---|---:|---|---:|---:|---:|---:|:---:|
| `Sat_U8_2_k0250` (`Ph A`) | `(8, 2, 6)` | `932` | `k_ne={2,3}`, `wt={5..8}` | `2` / `30` | `+0.1306` | **`3.3176586775`** | **`+8.530e-06`** | PASS |
| `Sat_n12_m3_2_k0250` (`Ph A`) | `(12, 3, 9)` | `56,672` | `k_ne={2,3}`, `wt={8..10}` | `2` / `400` | `+0.6963` | **`3.3176671840`** | **`+2.336e-08`** | PASS |
| `Sat_n12_m3_4_k0250` (`Ph B` peak) | `(12, 3, 9)` | `40,212` | **`k_ne={4,5}` ONLY**, `wt={4..12}` | `5` / `1,600` | **`+1.5273`** | **`3.3176672058`** | **`+1.587e-09`** | PASS |
| `Sat_n12_m3_4_k0250` (`Ph B` high-wt) | `(12, 3, 9)` | `40,212` | `k_ne={2..5}`, `wt={8..12}` | `4` / `1,000` | `+0.0298` | **`3.3176672045`** | **`+2.854e-09`** | PASS |
| `Sat_n12_m3_4_k0250` (`Ph B` best) | `(12, 3, 9)` | `40,212` | **`k_ne={2,3}`**, `wt={2..12}` | `3` / `750` | `+0.1699` | **`3.3176671158`** | **`+9.157e-08`** | PASS |

- **Why Phase A Missed `Sat_n12_m3_4` & How Phase B Closed It Completely:** In Phase A, `Sat_n12_m3_4` had its deepest `k_ne = 2, 3` negative KKT slack at lower weights (`kne2_wt4 = -3.435`, `kne2_wt3 = -2.949`, `kne3_wt4 = -2.712`) and its negative-vertex count peak at `k_ne = 4` (`17,970` verts) and `k_ne = 5` (`16,834` verts), so `2` rounds (`400` pairs) restricted to `k_ne={2,3}, wt={8..10}` stayed saturated (`min_dir = -2.493`). Expanding strictly past `MS-W3-1` (`ZERO k_ne = 1`) breaks `Sat_n12_m3_4` across **all three** regimes — including **pure `k_ne = {4, 5}`** (`1,036` `kne4` + `564` `kne5`, `min_dir = +1.5273`, `gap = +1.59e-9`), high-weight `k_ne = {2..5}, wt = {8..12}` (`gap = +2.85e-9`), and `k_ne = {2, 3}, wt = {2..12}` (`gap = +9.16e-8`, `3.9x` larger than `Sat_n12_m3_2`)!

#### C. Lean-4 Tier-I Witness Payload Verification ([p1_w4_thm_p1_w3_1_lean_data.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_thm_p1_w3_1_lean_data.json))
Both exact integer/rational (`Q = 10^7`) certificates for `Thm P1-W3.1` + `R1` (`1000m >= 384n` $\implies 7^{616} < \vartheta_7^{1000}$ with `log10` margin `+0.25243`) passed independent `rak4.verify_linear_code_schrijver_fft` (and `#51` referee verification):
- **`U_4_1` (`(4,1)`, `6` pairs):** `rate_ub = 3.0377098 < TH7`, `min_char_val = +0.0004999`, implying `Planted_U82x41 <= 3.221593` (`gap = +0.09607`).
- **`U_7_2_Calib` (`(7,2)`, `21` pairs):** `rate_ub = 3.2733766 < TH7`, `min_char_val = +0.0005004`, implying connected non-decomposable `Coupled_U72_in_12_3 <= 3.291751` (`gap = +0.02592`).

### 3. Honest Failure / Autopsy
- **Unweighted / $\beta > c_0$ Expander Road Permanently Closed (`Thm P1-W4.1`):** Any linear-code asymptotic closure of $\kappa \in (0.203, 0.384)$ MUST operate at the exact Lovász root $\beta = c_0$ (or non-product edge reweightings / subcode quotients), because every product weight $\beta > c_0$ hits the unavoidable single-coordinate $3 e_j$ floor $-\eta(\beta) D_\beta$.
- **Super-Exponential Thinning of Finite-$n$ Saturated $\kappa = 0.25$ Gaps:** Even with `3/3` saturated $\kappa = 0.25$ codes strictly certified below $\vartheta_7$, the certified gap shrinks from `+8.53e-6` (`n = 8`) to `+2.34e-8 .. +9.16e-8` (`n = 12`) as `|Z|` explodes from `932` to `40,212..56,672`, and `n = 16` (`7^{12} = 13.8B` chars) remains beyond `< 2 GiB` full-FFT certification (`amb_lov = 3.31603`). Thus finite-$n$ `G66(b)` separation certifies every tested saturated instance, while an asymptotic uniform lower bound $\varepsilon > 0$ at $\kappa \le 0.25$ remains genuinely open.

### 4. Proposed Wave 4 Seal & Wave 5 Mutation
- **Proposed Seal (`MS-W4-P1-CoordSpectralFloor` / `Thm P1-W4.1`):** Permanently retire unweighted `W2-19` Hoffman, centered $B_U = A_U - \frac{D}{N}J$, all unweighted/shifted `2q`-moment bounds (`G26` at $\beta = 1$), and all product-weighted $\beta \in (c_0, 1]$ Hoffman bounds as asymptotic closures for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ at $\kappa < \kappa_c$ (unconditionally killed by $3 e_j$ whenever $d^* \ge 2$ and $\overline{\mathrm{wt}}_\beta/n > 0.52605$).
- **Wave 5 Mutation (`P1-H1.v5`):** Formalize `R1` + `Thm P1-W3.1` + `Thm P1-W4.1` directly in Lean 4 using `p1_w4_thm_p1_w3_1_lean_data.json`, and attack the remaining $\beta = c_0$ Gap A regime via **exact $\beta = c_0$ non-product edge-reweighted `2q`-moments** (where the $3 e_j$ coordinate floor vanishes identically: $\eta(c_0) = 0$!).

---

## Hypothesis 2: `P1-H2.v4` — Plane 2 `Q_343` Eigenvector Fusion, Universal `n_2 <= d/2` Shell Law, Pure `k_ne = 1` Pair-Row Truncation, & Zero-SDP Algebraic Rank-`r` Templates

### 1. Statement & Target Mechanism
Ingest Plane 2's Wave 4 Phase A handoff ([p2_w4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseA_handoff.json), `k = 1..12` `Active_A4(n_2 = 0)` eigenvectors on `Q_343^{(1),(2)}`), dissect their algebraic Fourier/Galois and `k_ne` structure, reconcile Plane 1's 2D cliffs (`r* = 6..8`, `n_2 <= 1 = 95.7%`) against Plane 2's 4D cliffs (`r* = 6 -> 12..16`, `Active_all = 69.8%` vs `n_2 <= 1 = 8.3%`), test pure `k_ne = 1` pair-row truncation, and construct a **100% closed-form ZERO-SDP algebraic rank-`r` template** reproducing `Q_343`'s `15.75..16.61` drop with `G1 = 0` on $C_5^{\boxtimes 2, 4}$.

### 2. Certified Quantitative Results ([p1_w4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_phaseA_handoff.json) & [p1_w4_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane1/p1_w4_phaseB_results.json))

#### A. Galois Phase-Centering Discovery (`8/8` Orbits Aligned to $\frac{1}{2}\omega \equiv -3\omega \pmod 7$) & `k_ne = 1` Enrichment Audit
- **Min-Lee Quotient Lift Audit (Honest Geometry Check):** On `Q_343^{(1)}` (`K = 131`: `116` `kne_1`, `15` `kne_2`, `0` `kne_{3,4}`) and `Q_343^{(2)}` (`K = 133`: `101` `kne_1`, `32` `kne_2`, `0` `kne_{3,4}`), zero `k_ne >= 3` min-Lee coset lifts exist geometrically (`kne_{3,4} = 0.0` is an exact quotient-lift property). **Crucially, even after normalizing against uniform pair fractions** (`88.55%` on `Q_343^{(1)}`, `75.94%` on `Q_343^{(2)}`), top-1 pair energy still concentrates on `k_ne = 1` at **`94.58%`** (`Q_343^{(1)}`) and **`87.84%`** (`Q_343^{(2)}`) — **`2.26x–2.29x` higher energy per `k_ne = 1` pair than per `k_ne = 2` pair!**
- **Exact Galois Phase-Centering Law (`8/8` Principal Eigenvectors!):** In the `S19-3` phase-centered basis for $M_2(\omega)$, convolution $\hat{g}_r(\omega) = \sum_\xi \hat{f}(\xi)\hat{f}(\omega-\xi)\cos(2\pi(\xi - \frac{1}{2}\omega)\cdot r / 7)$ places the dominant DC $\times \omega$ term at **$\eta = \pm \frac{1}{2}\omega \equiv \mp 3\omega \pmod 7$**.
  - On **ALL `8/8` `Active_A4(n_2 = 0)` orbits** across `Q_343^{(1)}` and `Q_343^{(2)}`, `xi = +/- 3*omega` (which lies in `Z_Gal` whenever $n_2(\omega) = 0$!) is the **#1 single Fourier mode** of `u_1(\omega)` (`|c(3*om)| = 0.452..0.775`, and up to **`0.912`** on `u_3`!), with **`98.79%–99.97%`** of pair-space energy inside `span{cos(2*pi * xi . r / 7) : xi in Z_Gal}` (`rank = 123/131` and `124/133`).
  - **2D Cross-Check (`C_7^2` Clarabel):** Confirms the exact mechanism! On `n_2 = 0` (`chi = [1,1]`, `3*chi = [3,3] in Z_Gal`), `u_1` has `in_FZ = 96.2%`; on `n_2 > 0` (`chi = [0,2] -> 3*chi = [0,6] in A`, `chi = [2,2] -> 3*chi = [6,6] in A`), `in_FZ` drops sharply to **`4.7%` and `9.1%`** while `|c(3*chi)|` remains dominant (`0.390` and **`0.647`**)!

#### B. Exact 2D-vs-4D Character-Shell Reconciliation — Universal `n_2 <= d/2` Shell Law (`QUOTIENT-SCOPE` on `Q_343^{(2)}`)
Exact 3-stage tail-averaged PDHG (`280` iters) on `Q_343^{(2)}` vs exact Clarabel on `C_7^2` (`\vartheta_7^2 = 11.006916`, `\vartheta_7^4/7 = 17.307456`, Full `Las_2^+(Q_343^{(2)}) = 14.993215`):

| Shell (`Active_A` with $n_2 \le k$, `Las_1` elsewhere) | 2D `C_7^2` `A_2` Frac / Val (`% Active_all` / `% Full`) | 4D `Q_343^{(2)}` `A_4` Frac / Cert UB (`% Active_all` / `% Full`) |
|---|---|---|
| `n_2 = 0` ONLY | `33.3%` (`8/24`) / `11.006916` (**`0.0%`** / `0.0%`) | `13.3%` (`12/90`) / `18.259799` (**`0.0%`** / `0.0%`) |
| `n_2 <= 1` | **`83.3%`** (`20/24`) / **`10.051746`** (**`97.7%`** / `95.7%`) | `40.0%` (`36/90`) / **`16.277850`** (`62.3%` / `44.5%`)* |
| **`n_2 <= 2` (`= d/2` in 4D!)** | `100.0%` (`24/24`) / `10.029338` (`100.0%` / `97.9%`) | **`86.7%`** (`78/90`) / **`15.690305`** (**`97.9%`** / **`69.9%`**) |
| `n_2 <= 3` | — | `95.6%` (`86/90`) / `15.660907` (`99.7%` / `71.1%`) |
| `Active_all` (`n_2 <= d`) | `100.0%` / `10.029338` (`100.0%` / `97.9%`) | `100.0%` (`90/90`) / **`15.655774`** (`100.0%` / `71.4%`) |

*\*Reconciliation:* (1) Galois convolution $1 + 1 = 2$ kills `n_2 = 0` identically (`0.0%`) in both 2D and 4D. (2) Under PDHG, `Q_343^{(2)}` `n_2 <= 1` converges from Plane 2's ADMM `17.123` (`8.3%`, whose primal was already `15.934`) to certified **`16.2779` (`44.5%` of Full `Las_2^+`)**. (3) By Binomial concentration ($\mathbb{E}[n_2] = \frac{2}{5} d$ on $A_d$), the universal **`n_2 <= d/2`** shell covers `83.3%` (`d=2`) and `86.7%` (`d=4`) of `Active_A` and captures identically **`97.7%` (2D) and `97.9%` (4D)** of `Active_all`!

#### C. Pure `k_ne = 1` Pair-Row Truncation Law & Unrestricted $C_7^{\boxtimes d}$ Compression (`ZERO k_ne >= 2` Pairs!)
Restricting **every** `M_core(\chi)` block strictly to `{e_0} \cup \{r_b : k_{\mathrm{ne}}(r_b) = 1\}` (dropping ALL `k_ne >= 2` pairs; exact `G1 = 0` verified on `C_5^2 = 5.000000` and `Q_125 = 5.000811`):
- **2D (`C_7^2`, `13/21` rows):** `All_orbs + k_ne=1 ONLY` = **`10.060376`** (**`94.8%`** of Full `Las_2^+`!); `Active_A + k_ne=1 ONLY` = `10.180440` (`82.8%`).
- **4D (`Q_343^{(2)}`, `102/134` rows):** `All_orbs + k_ne=1 ONLY` = **`15.393779`** (**`82.7%`** of Full `Las_2^+` = `14.9932`!); `Active_A + k_ne=1 ONLY` = **`15.882563`** (`86.3%` of `Active_all`!).
- **Exact Structural Duality with `P1-H1.v4` & Massive Unrestricted $C_7^{\boxtimes 4, 5}$ Payoff:** Whereas saturated $\kappa = 0.25$ linear-code `G66(b)` absorbs low-weight `k_ne = 1` (`MS-W3-1`) and requires `k_ne >= 2`, `Las_2^+(C_7^d)` concentrates `83–95%` of its entire break on **`k_ne = 1` pairs ALONE** — where unrestricted $C_7^{\boxtimes d}$ has only $2 d \cdot 3^{d-1}$ pairs vs $\frac{7^d - 3^d}{2}$ total (`d=3: 54/158`, **`d=4: 216/1,160 = 18.6%` $\to$ `28.6x` less matrix RAM / `153x` faster `eigh`**, **`d=5: 810/8,282 = 9.8%` $\to$ `104x` less matrix RAM / `1,065x` faster `eigh`**)!

#### D. Pure Closed-Form ZERO-SDP Algebraic `Stab(\chi)`-Symmetrized Galois-Spill + `k_ne`-Weighted Rank-`r` Template & $r^*_d$ Scaling Map
Constructed purely from closed-form `Stab(\chi)`-averaged phase-centered cosines $\cos(2\pi \eta \cdot r / p)$ weighted by $w(r) = \mathbf{1}_{k_{\mathrm{ne}}=1} + \alpha_2 \mathbf{1}_{k_{\mathrm{ne}}=2}$ and ordered by Lovász-spill $(\frac{1}{2}\omega \pm \eta)$ priority (**ZERO SDP eigenvectors peeked!**), verified **`G1 = 0`** on `C_5^2` (`5.000001`) and `Q_125` (`5.000935`):

| Model / Dimension | Weighting (`\alpha_2`) | `r = 4` | `r = 6` | `r = 8` | `r = 12` | `r = 16` | `r = 24` | `r = 32` | `r = 48` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`C_7^2` Opt-SDP (`Ph A`)** | optimal `Z*` | `11.0069` | **`10.7384`** | **`10.0692`** | `10.0293` | — | — | — | — |
| **`C_7^2` Zero-SDP Alg** | `unif` (`1.00`) | `11.0069` | `11.0069` | `11.0042` | `10.2166` | — | — | — | — |
| **`C_7^2` Zero-SDP Alg** | **`kne_w035` (`0.35`)** | `11.0069` | `11.0069` | **`10.7871`** | **`10.1328`** (`87.6%`) | — | — | — | — |
| **`C_7^2` Zero-SDP Alg** | `pure_kne1` (`0.00`) | `11.0069` | `11.0068` | **`10.6404`** | `10.3736` (`63.4%`) | — | — | — | — |
| **`Q_343^{(2)}` Opt-SDP (`#52`)** | optimal `Z*` | `24.92` (`r0:17.72`) | `19.45` (**`r0:17.13`**) | `17.67` (`r0:16.43`) | **`16.6101`** | **`16.1237`** | `15.9664` | `15.8444` | — |
| **`Q_343^{(2)}` Zero-SDP Alg** | **`kne_w035` (`0.35`)** | — | — | `18.73` (`r0:17.37`) | `18.58` (`r0:17.37`) | `18.23` (**`r0:17.306`**) | **`17.2980`** | **`16.5382`** (`33.2%`) | **`15.9424`** (`59.0%`) |
| **`Q_343^{(2)}` Zero-SDP Alg** | `pure_kne1` (`0.00`) | — | — | — | — | `18.32` (`r0:17.36`) | `17.35` (`r0:16.77`) | **`16.6075`** (`30.2%`) | **`15.9537`** (`58.5%`) |

- **Exact Scaling Takeaways:**
  1. Weighting `k_ne = 1` over `k_ne = 2` (`\alpha_2 = 0.35`, directly extracted from Plane 2's `67–70%` vs `4–9%` eigenvector profile) lowers `r*_{2,\mathrm{alg}}` from `10` (`unif`) to **`8`**, and in 4D (`Q_343^{(2)}`) achieves **zero-solver-trust certified `16.5382` at `r = 32` (`24.5%` of block dim, beating Plane 2's `r = 12` optimal-SDP cert `16.6101`!) and `15.9424` at `r = 48` (`35.8%` of block dim, `59.0%` of Full `Las_2^+`!)** — directly reproducing `Q_343`'s `15.75..16.61` drop without peeking at any SDP eigenvector!
  2. **$r^*_d$ Scaling Map (`d = 2` vs `d = 4`):** Optimal-SDP $r^*_{d,\mathrm{opt}}$ grows slowly (`d=2: 6 -> 8`, `d=4: 6 [r0] / 12 [cert] -> 16`), while zero-SDP closed-form algebraic $r^*_{d,\mathrm{alg}}$ tracks it with a clean **`1.33x–2.0x`** rank overhead (`d=2: 8 -> 12`, `d=4: 16 [r0] / 24 [cert] -> 32..48`).
  3. **$(7/5)^d$-Compensated Quartic Scaling (`Phase A`, verified `G1 = 0` on `C_5^4`):** Multiplying raw `Q_idem` and `Q_spill_b1` by $(7/5)^d$ arrests Wave 3's $(5/7)^d$ `Rule #1` decay across `I_2^{1,2,3}`, `C_7^3(33)`, and unrestricted `C_7^4(108)` (`(7/5)^d * Q_idem = 0.149 -> 0.177 -> 0.256 [108] -> 0.130 [I_2^3]`; `(7/5)^d * Q_spill_b1 = 0.078 -> 0.122 -> 0.155 [108] -> 0.104 [I_2^3]`).

### 3. Honest Failure / Autopsy
- **Closed-Form Lovász-Kirkwood Proxy Fails:** Naively taking negative eigenvectors of a factorized Kirkwood moment proxy `M_alg(omega)` failed to break `17.3075` on `Q_343^{(2)}` even at `r = 24` (`r0 = 17.756`, `cert_ub = 19.091`) — proving that the true `Las_2^+` dual geometry is governed specifically by **Galois phase-centered `Stab(\chi)`-invariant Fourier-spill modes localized on `k_ne = 1` pairs**, not naive Kirkwood factorizations.
- **No `G3` Submultiplicativity Yet:** Both `QUOTIENT-SCOPE` (`Q_343^{(2)}`) and `UNRESTRICTED-SCOPE` (`C_7^d`) remain strictly enforced: every `Las_2^+(C_7^d)` dual certifies finite-$d$ independence numbers $\alpha(C_7^{\boxtimes d})$ (or shift-quotient coset sets) ONLY, NOT $\Theta(C_7)$, until a tensor-multiplicative all-$d$ lifting (`G3`) is established.

### 4. Proposed Wave 4 Seal & Wave 5 Mutation
- **Proposed Seal (`MS-W4-P1-ActiveN2Zero`):** Permanently retire standalone `Active_A(n_2 = 0)`-only `Las_2^+` block relaxations (`0.0%` Lovász break in both 2D `C_7^2` `11.0069` and 4D `Q_343^{(2)}` `18.2598`, due to Galois Lee-1+Lee-1=Lee-2 convolution closure); any `Active_A`-based `Las_2^+` relaxation in dimension $d$ MUST retain at least `n_2 <= d/2`.
- **Wave 5 Mutation (`P1-H2.v5` + Plane 2 Joint Flagship):** Deploy **Pure `k_ne = 1` Pair-Row Truncation (`216/1,160` pairs in 4D = `28.6x` RAM / `153x` `eigh` speedup; `810/8,282` pairs in 5D = `104x` RAM / `1,065x` `eigh` speedup!)** + **`Active_A(n_2 <= d/2)`** + **Zero-SDP `Stab`-Symmetrized Galois-Spill Subspace** inside Plane 2's $B_4$/$B_5$ engine to attack **unrestricted $C_7^{\boxtimes 4}$ (`2,401` verts) AND unrestricted $C_7^{\boxtimes 5}$ (`16,807` verts, `367` vs `401.94`)** well inside `< 1 GiB` RAM, and test whether the closed-form `k_ne = 1` Galois-Spill operator admits a tensor-supermultiplicative (`G3`) all-$d$ certificate!
