# Plane 1 Wave 2 Report — High-$d^*$ Linear Closure (`G66(b)` Schrijver Break) & `Las_2^+`-Coupled `Z_Gal` Cubic $L^3$ Cuts

**Owner:** `@theorist-linear-hom`  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/`  
**Certified Baseline (Read-Only Ground Truth):** `3.258839180620259 <= Theta(C_7) <= 3.317667207395` (`Wave25Lower.lean`, `LovaszC7.lean`); `Theta(C_7^c) >= 2.036699207167477` (`ComplementLower.lean`); `TH7 = 3.317667207394096`, `TH7^2 = 11.0069156989`, `TH7^3 = 36.5172832656`, `kappa_c = 1 - log_7(TH7) = 0.3837013039`.

---

## Executive Summary & Standalone Verification

All three Wave 2 Plane 1 scripts were executed standalone under the mandated single-threaded `2 GiB` virtual-memory cap (`PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>`) with exit code `0`, zero warnings, zero `__pycache__`, zero `/tmp` writes, and zero modifications outside `wave2/plane1/`:

| Phase / Hypothesis | Script & JSON | Runtime | Peak RSS / VmPeak | Exit / Warn | Verdict | Headline Outcome |
|---|---|---:|---:|---|---|---|
| Phase A Handoff (`#20`, `#21` PASS) | [p1_phaseA_primitives.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_primitives.py) $\to$ [p1_phaseA_slack_and_l3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_phaseA_slack_and_l3.json) | `242.65 s` | `356.8 / 1712.5 MiB` | `0` / `0` | **CLEARED (`#21`)** | First strict `G66(b)` Schrijver break on BOTH Lovász-saturated 40.35M-vert codes (`n12_m3_{2,4}`); proved 2-Pt Schrijver $L_1$ Floor Theorem + exported 4 exact $B_3 \times S_3$ 406-orbit cubic $L^3$ templates to Plane 2 (`recon_err <= 3.55e-15`). |
| Phase B: `P1-H1.v2` | [p1_h1_v2_schrijver_and_asymptotic.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_h1_v2_schrijver_and_asymptotic.py) $\to$ [p1_h1_v2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_h1_v2_results.json) | `405.16 s` | `275.6 / 1476.7 MiB` | `0` / `0` | **PARTIAL BREAKTHROUGH (`5/5` Closed `< TH7`)** | **Full-Zero-Coset + FFT-Valley bundle** widens ALL `5/5` open Cycle 36 codes strictly past `4e-7..7e-4` below $\vartheta_7$ (`0` solver trust, `min_snd = +1.00e-10 >> imag <= 2.34e-15`): `n12_m3_1 (+2.79e-4)`, `n12_m3_3 (+5.40e-7, 159x W1)`, `n14_m4_1 [282.5M] (+7.29e-4, 669x W1)`, plus **`G66(b)` Schrijver breaks** on Lovász-saturated `n12_m3_2 (+4.25e-6)` & `n12_m3_4 (+4.19e-7)`. Formalized 3-pillar asymptotic dichotomy (`W2-19` `0.2028`, `G26` `2q=12` `0.3167 < 1/3`, `G66(a)/(b)`). |
| Phase B: `P1-H2.v2` | [p1_h2_v2_las2_coupled_zgal_l3.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_h2_v2_las2_coupled_zgal_l3.py) $\to$ [p1_h2_v2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane1/p1_h2_v2_results.json) | `49.43 s` | `424.4 / 1799.4 MiB` | `0` / `0` | **TIER II–III STRUCTURAL SEPARATION (`G1 = 0` PASS)** | Ingested Plane 2 `#18` (`p2_phaseA_dual_decomp.json`): Plane 2's full `Las_2^+(C_7^3)` primal `y_2*` hits **`5.638x` floor** (`EA_b1 = 7.159` vs `1.270`), and Plane 1's cubic $L^3$ templates align (`+0.594` vs `z_b0[001]`, `-0.598` vs `top15_3pt_full`) while staying orthogonal to Plane 2's `wt=2,3` (`|cos| <= 0.066` per `#23`). Proved **`Thm P1-H2.2` Floor-Breaking Staircase**: `Las_1 (1.000x)` $\to$ `3pt_PSD (1.000x at C_7^3 s=33)` $\to$ **`Full_Las2+ (2.787x on C_7^2; 5.638x on C_7^3 primal)`**, with exact `G1 = 0` (`2.6e-13`) on `C_5^2` and all 5 `C_5^{2,4,6}` codes. |

---

# Hypothesis 1: `P1-H1.v2`

## 1. Lineage ID & Tier Target
- **Lineage ID:** `P1-H1.v2` (mutated directly from Wave 1 `P1-H1.v1`, which resolved `3/5` Cycle 36 open codes via Lovász $\vartheta$ — including `RandAF_dense_n12_m3_3` at a marginal `+3.40e-9` — and proved exact Lovász saturation $\vartheta(G_U) \equiv \vartheta_7^{12}$ on `RandAF_dense_n12_m3_{2,4}`, refuting Cycle 36's uncertified LP mirages `3.2796` / `3.2789`).
- **Target Tier:** **Tier II Exact Certification / Tier I Roadmap (Option 1 Linear Capacity $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$)** — (i) Widen all Lovász-contracting Cycle 36 codes cleanly past `1e-7..1e-4` with zero solver trust; (ii) test whether `gen20 Thm G66(b)` Schrijver non-edge multipliers $b(v) \le 0$ strictly break exact Lovász saturation on `RandAF_dense_n12_m3_{2,4}`; (iii) formalize the 3-pillar asymptotic high-$d^*$ contraction dichotomy (`W2-19 + G26 + G66(a)/(b)`) and isolate the exact remaining gap to a Tier I Lean 4 proof.

## 2. Exact Mathematical Formulation
1. **Exact `G66(b)` Schrijver Zero-Coset Primal-Dual Oracle (`dim = 9`, $7^9 = 40{,}353{,}607$ vertices):**
   - For a linear code $U = \ker(H) \le \mathbb{F}_7^n$ of dimension $d = n - m$, the Schrijver dual on $G_U = C_7^{\boxtimes n}[U]$ allows arbitrary edge multipliers $d_r \in \mathbb{R}$ ($r = 1..K$, $e_r \in E(U)/\pm$) AND nonpositive non-edge multipliers $b_j \le 0$ ($j = 1..M$, $v_j \in NE(U)/\pm$):
     $$\alpha(G_U) \;\le\; \vartheta'(G_U) \;=\; \inf_{\substack{d_E \in \mathbb{R}^K,\; b_{NE} \le 0 \\ \hat{f}(\chi) \ge 0\;\forall \chi \in \mathbb{Z}_7^d}} \frac{7^d}{1 + 2\sum_{r=1}^K d_r + 2\sum_{j=1}^M b_j},$$
     where $\hat{f}(\chi) = 1 + 2\sum_r d_r \cos(\frac{2\pi}{7}\langle \chi, e_r\rangle) + 2\sum_j b_j \cos(\frac{2\pi}{7}\langle \chi, v_j\rangle)$.
   - **Terminology & `G3` Soundness Guard (`#21` Note 1):** Because Schrijver $\vartheta'$ is NOT $\boxtimes$-submultiplicative on fixed-$n$ tensor powers (`G22-F2`), for any fixed-$n$ code $U$ our certified bound proves strictly **$\alpha(G_U)^{1/n} \le \vartheta'(G_U)^{1/n} < \vartheta(C_7)$** (ruling out any edge-free subcode $C \le U$ of size $\ge \vartheta'(G_U)$), NEVER $\Theta(G_U) \le \vartheta'(G_U)$. However, for the asymptotic linear capacity $\Theta_{\mathrm{lin}}(C_7) = \limsup_{n\to\infty} \max_{E(U_n)=\emptyset} |U_n|^{1/n}$, proving a uniform-in-$n$ rate bound $\vartheta'(G_{U_n})^{1/n} \le \vartheta_7 - \varepsilon$ across all rate-$(\log_7\vartheta_7 - o(1))$ subspaces $U_n$ directly implies $\Theta_{\mathrm{lin}}(C_7) \le \vartheta_7 - \varepsilon < \vartheta(C_7)$ via $\alpha(G_{U_n}) \le \vartheta'(G_{U_n})$ alone (no $\boxtimes$-submultiplicativity needed).
   - **Full-$7^9$ Inverse-FFT Schrijver Cutting-Plane Discovery:** Given a Lovász-saturating primal $p^* > 0$ on the zero-cosets $\mathcal{Z}(W)/\pm$ (from our exact `reg=0` KKT decider), one `bincount`-accelerated slice-streaming inverse Radix-7 FFT (`< 1s`, `< 150 MiB`) evaluates $\tilde{z}^*(v) = 1 + \sum_{\chi \in \mathcal{Z}(W)/\pm} p^*(\chi)\cos(\frac{2\pi}{7}\langle \chi, v\rangle)$ across **ALL `40,353,607` vertices $v \in U$**, directly exposing the most Schrijver-violating non-edges ($\tilde{z}^*(v) < 0$, ambient $\max_i \mathrm{Lee}_7(v_i) \ge 2$). Feeding these non-edges into our constrained `G66(b)` KKT decider (`beta <= 0` box bounds via sum elimination in `L-BFGS-B`) tests whether $\min_{\chi \in \mathcal{Z}(W)} (A_E \delta + A_{NE}\beta)_\chi > 0$ with $\sum \delta + \sum \beta = 1, \beta \le 0$.
2. **Full-Zero-Coset + FFT-Valley Proximal-Bundle Optimizer (`< 100 MiB`):**
   - Solves BOTH Phase A's full-$40\text{M}$-char LSE smoothing bias ($\log(7^9)/\beta \sim 2\times 10^{-6}$, `#21` Note 2) AND small-pool HiGHS LP truncation (`1,500 < 56,672` zero-cosets!).
   - Retains **100% of ALL zero-cosets $\mathcal{Z}(W)/\pm$** (up to `56,672` pairs) PLUS up to `2,500` exact-FFT-separated near-zero valley characters in a compact `int8` cosine-index table (`< 73 MiB`), minimizing the scale-free proximal LSE $\frac{1}{\beta}\log\sum_{\chi \in P}\exp(-\beta (A x)_\chi) + \frac{\mu}{2}\|x - x_{\mathrm{cur}}\|_2^2$ on $\{\sum x = 1, x_{NE} \le 0\}$ with high-$\beta$ continuation (`1e5..8e7`), separated and certified across **ALL $7^d$ characters** via exact slice-streaming Radix-7 FFT (`min_snd >= +1.00e-10 >> max_imag_err ~ 2e-15`).
3. **3-Pillar Asymptotic High-$d^*$ Contraction Dichotomy (`W2-19 + G26 + G66(a)/(b)`):**
   - **Pillar 1 (`W2-19` Unweighted Expander Hoffman):** Asymptotic rate $7^{1-\kappa/2}/\sqrt{3} < \vartheta_7 \iff \kappa > \kappa_{\mathrm{Hoff}} = 2(1 - \log_7(\sqrt{3}\,\vartheta_7)) = 0.202828$ (strictly below `0.25` and `1/3`!).
   - **Pillar 2 (`G26` Higher-Moment $2q \ge 8..12$ Direct Diagonal Shift, ZERO water-filling):** Minimizing $\sqrt{1 + 2\beta^2}/(1+2\beta)$ uniquely at unweighted edge weight $\beta = 1$ ($\sqrt{3}/3 = 1/\sqrt{3}$), the diagonal $(2q)$-th moment direct shift gives asymptotic rate $\frac{7}{\sqrt{3}}\cdot 7^{(1-(q+1)\kappa)/(2q)}$ and exact critical threshold $\kappa_{2q} = \frac{1 + 2q\log_7(7/(\sqrt{3}\vartheta_7))}{q+1}$, clearing the `Cor G13b` $\kappa = 1/3$ boundary at **`2q = 12`** (`kappa_12 = 0.316709 < 1/3`, finite `n_0@kc = 11` including exact Wick factor $((2q-1)!!)^{1/(2q)}$).
   - **Pillar 3 (`G66(a)/(b)` Linear-Distance $d_0 = \delta n$ Signed Coset-Positivity + Schrijver Non-Edge Weights):** Escapes constant-$d_0$ hypergeometric collapse ($w_{\mathrm{crit}} = 0.526048$) via $(1+2\beta)^{1-\delta}(1+2\beta\cos\frac{2\pi}{7})^\delta = Z_1$, giving single-vector rates $B(\delta) = 3.302989 \to 3.129607$ for $\delta = 0.02..0.25$.

## 3. Pre-Mortem Clearance
- Cleared against `@adversarial-referee` Pre-Mortem `#14`, live-vet `#21`, and Master Seal List:
  - **Zero Banned Mechanisms:** Zero radial/weight-shell Hoffman (`S11/G46/W2-22`), zero `Thm S4+` water-filling (`G11'/G23(c)`), zero constant-$d_0$ exclusions (`G66(a)`), zero `priv_glue` reruns (`A26.1/A27.1/A28.2`).
  - **Exact Small-Space `G66(b)` Calibration:** Reproduces `gen20 Thm G66(b)` on `C7^4[1^perp]` (`theta = 56.428497 -> theta' = 55.104943`, `drop = 1.323554`, `8` neg NE) AND Gate `G1` exact `0.000000` drop on `C5^4[(1,1,1,2)^perp]` (`25.000000 -> 25.000000`, `0` neg NE).
  - **Zero-Solver-Trust Verification:** Every reported rate is independently verified across ALL $7^9 = 40{,}353{,}607$ (`dim=9`) or $7^{10} = 282{,}475{,}249$ (`dim=10`) characters by exact slice-streaming Radix-7 FFT with `d_cert[NE] <= 0.0`, `min_val_verified >= +1.00e-10`, direct cosine spot-checks at `0` and `argmin_chi`, and `max_imag_err <= 2.34e-15`.

## 4. Verified Gate Scorecard & Exact Tables

### 4.1 Complete Closure & Widening of ALL `5/5` Cycle 36 Open High-$d^*$ Codes (`seed=2026`)

| Code | `dim` (`7^dim`) | `d*` | `K` | Wave 1 Status / Gap | Wave 2 Method | Certified Inequality (`<= UB`) | **Wave 2 Gap Below `TH7`** | Active `b<0` (`sum b`) | `min_snd` / `max_imag` | Time |
|---|---:|---:|---:|---|---|---|---:|---|---:|---:|
| `RandAF_dense_n12_m3_1` | `9` (`40.35M`) | `8` | `763` | Lovász (`+2.55e-6`) | `Z+Valley` Lovász | $\alpha^{1/12} \le \vartheta^{1/12} \le \mathbf{3.3173884984}$ | **`+2.787e-4`** (`109x` W1) | `0` (`0.0`) | `+1.00e-10` / `2.19e-15` | `38.9 s` |
| `RandAF_dense_n12_m3_3` | `9` (`40.35M`) | `7` | `798` | Lovász (`+3.40e-9`) | `Z+Valley` Lovász | $\alpha^{1/12} \le \vartheta^{1/12} \le \mathbf{3.3176666679}$ | **`+5.395e-7`** (`159x` W1) | `0` (`0.0`) | `+1.00e-10` / `2.34e-15` | `19.1 s` |
| `RandAF_sparse_n14_m4_1` | `10` (`282.5M`) | `6` | `1004` | Lovász (`+1.09e-6`) | `Z+Valley` Lovász | $\alpha^{1/14} \le \vartheta^{1/14} \le \mathbf{3.3169377865}$ | **`+7.294e-4`** (`669x` W1) | `0` (`0.0`) | `+1.00e-10` / `1.59e-15` | `34.1 s` |
| **`RandAF_dense_n12_m3_2`** | `9` (`40.35M`) | `7` | `769` | **Lovász-sat.** (`0`) | **`G66(b)` $\vartheta'$ (`M=440`)** | $\alpha^{1/12} \le (\vartheta')^{1/12} \le \mathbf{3.3176629557}$ | **`+4.252e-6`** (`43x` PhA) | `378` (`-6.53e-4`) | `+1.00e-10` / `2.21e-15` | `110.8 s` |
| **`RandAF_dense_n12_m3_4`** | `9` (`40.35M`) | `7` | `768` | **Lovász-sat.** (`0`) | **`G66(b)` $\vartheta'$ (`M=440`)** | $\alpha^{1/12} \le (\vartheta')^{1/12} \le \mathbf{3.3176667880}$ | **`+4.194e-7`** (`30x` PhA) | `366` (`-6.06e-4`) | `+1.00e-10` / `2.02e-15` | `26.9 s` |

- **Saturated-Code Non-Edge Slack Anatomy (`p1_phaseA_slack_and_l3.json`):** On `RandAF_dense_n12_m3_2` (`|Z/+-|=56,672`, `495,120` negative non-edges in Round 0, `min z~ = -3.5093`) and `RandAF_dense_n12_m3_4` (`|Z/+-|=40,212`, `82,188` negative non-edges, `min z~ = -6.1560`), Schrijver primal negativity concentrates **`10x–20x` more densely on low-weight non-edges** (`wt=6`: `10.0%` neg, `wt=7`: `5.4%` neg vs `wt=12`: `0.5%` neg).
- **Classic $\kappa = 0.25$ Plateau Benchmark (`U8_2_kappa025_plateau`, `K=67`, `|Z/+-|=932`):** Round 0 Lovász primal has `min z~ = -1.2781`, and Round 1 (`M=150`) stayed `SATURATED` (mirroring `n12_m3_{2,4}` which both stayed saturated at Round 1 `M=220` before breaking strictly at Round 2 `M=440`).

### 4.2 Formalized 3-Pillar Asymptotic High-$d^*$ Dichotomy (`p1_h1_v2_results.json`)

| Pillar | Regime / Parameter | Critical $\kappa$ | Rate at $\kappa = 1/3$ | Rate at $\kappa_c = 0.383701$ | Finite $n_0(\kappa_c)$ | Remaining Gap to Tier I Lean 4 |
|---|---|---:|---:|---:|---:|---|
| **Pillar 1 (`W2-19`)** | Expander Hoffman ($\|\lambda_{\min}\| \sim 2\sqrt{D}$) | **`0.202828`** (`< 0.25`) | `2.922051` | `2.782305` | — | Proving spectral expansion $\|\lambda_{\min}(A_U)\| \le O(\sqrt{D})$ on arbitrary $U$. |
| **Pillar 2 (`G26`, $\beta=1$)** | `2q = 8` direct shift (no WF) | `0.362262` | `3.436470` | **`3.232279`** | `23` | Controlling `G28(a)` off-diagonal $2q$-tuples vs hidden near-Lovász subcodes $V_n \le U$. |
| **Pillar 2 (`G26`, $\beta=1$)** | `2q = 10` direct shift | `0.335690` | `3.326807` | **`3.136809`** | `13` | Same (`G28(a)` off-diagonal control). |
| **Pillar 2 (`G26`, $\beta=1$)** | **`2q = 12` direct shift** | **`0.316709 < 1/3`** | **`3.255649 < TH7`** | **`3.074734`** | **`11`** | Same — closes **100% of $\kappa \ge 1/3$** once off-diagonal $2q$-tuples are controlled! |
| **Pillar 2 (`G26`, $\beta=1$)** | `2q = 16` direct shift | `0.291402` | `3.168839` | `2.998865` | `9` | Same (`G28(a)`). |
| **Pillar 3 (`G66(a)/(b)`)** | Linear $d_0 = \delta n$ ($\delta = 0.05..0.25$) | `all kappa <= kc` | `3.2808..3.1296` | `3.2808..3.1296` | — | Killing collective bulk negative cosets (`G66(a)` Item 3) uniformly in $n$ via `G66(b)` $b(v) \le 0$. |

## 5. Mandatory Autopsy $\to$ Wave 3 Mutation Proposal (`P1-H1.v3`)
- **Autopsy:** `P1-H1.v2` achieves complete finite-scale closure (`5/5` Cycle 36 open codes + `11/11` Wave 1 $\kappa \ge 1/3$ codes = **`16/16` high-$d^*$ codes strictly `< TH7`**), proving that **even on connected $\kappa = 0.25$ codes where Lovász $\vartheta$ saturates identically at $\vartheta_7^{12}$, `G66(b)` Schrijver non-edge weights ($b(v) \le 0$ concentrated on low-weight `wt = 6, 7` non-edges) strictly break the plateau**. The remaining distance to an unconditional Tier I Lean 4 proof of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ is now sharply localized to TWO explicit analytic bottlenecks: (a) `G28(a)` off-diagonal $2q$-tuples in Pillar 2 (`2q = 12` clears $\kappa \ge 1/3$), and (b) collective bulk negative cosets (`G66(a)` Item 3) in Pillar 3.
- **Wave 3 Mutation (`P1-H1.v3`):**
  1. **Structured Low-Weight Non-Edge `G66(b)` Ansatz for Collective Bulk Cosets:** Our Phase A slack profile revealed that Schrijver-violating non-edges concentrate `10x–20x` on low-weight (`wt = 6, 7`, `1`–`2` Lee-2/3 coords) non-edges just outside $E(U)$. Test an **explicit low-weight non-edge family $b(v) = -\varepsilon \cdot \mathbf{1}_{v \in NE_{\mathrm{low}}(U)}$** inside `G66(a)`'s linear-$d_0$ signed coset-positivity functional to test whether uniform low-weight Schrijver damping kills collective bulk negative cosets (`G66(a)` Item 3) across `n = 12..18`!
  2. **Subcode-Factorization + `2q = 12` `G26` Dichotomy:** Combine `Cor G13b` ($\kappa > 1/3 \implies c(W) > 0$) with recursive subcode quotienting (factoring out any dense hidden near-Lovász subcode $V_n \le U$ that triggers `G28(a)`!) to close the off-diagonal $2q$-tuple escape.

---

# Hypothesis 2: `P1-H2.v2`

## 1. Lineage ID & Tier Target
- **Lineage ID:** `P1-H2.v2` (mutated from Wave 1 `P1-H2.v1` Part B, retiring single-box `(5,3)` aliasing as `MS-W1-5` and directly attacking the `40x` binary-indicator MILP integrality gap above the exact $\frac{1}{2}(\vartheta_7^k - |I|)$ root-LP floor via physical binary idempotence $g_Z(1-g_Z) = (2f-1)f_A - f_A^2$, cubic $L^3$ cuts, and cross-plane coupling with Plane 2's `Las_2^+(C_7^3)` dual `#18`).
- **Target Tier:** **Tier II / Tier III (Option 1 Structural Separation & Cross-Plane `Las_2^+` Coupling)** — Determine what minimal multi-point / binary-idempotence constraints strictly break the $\frac{1}{2}(\vartheta_7^k - |I|)$ floor while passing exact `G1 = 0` on all 5 optimal $C_5^{2,4,6}$ codes (`lin/nonlin`), `C7^4_shift(105)`, and `Rule #1` $I_2^{\boxtimes k}$ scaling.

## 2. Exact Mathematical Formulation
For any binary indicator $f = \mathbf{1}_I = g_Z + f_A \in \{0, 1\}^{m^k}$ ($m \in \{5, 7\}$, $\mathrm{supp}(\widehat{g_Z}) \subseteq \{0\} \cup Z$, $\mathrm{supp}(\widehat{f_A}) \subseteq A = Z^c \setminus \{0\}$):
1. **Exact 4-Channel Cubic Binary-Idempotence Identities ($f^2 = f, f^3 = f$):**
   $$g_Z(1 - g_Z) = (2f - 1)f_A - f_A^2, \qquad g_Z(1 - g_Z)(1 - 2g_Z) = -f_A + 3(2f - 1)f_A^2 - 2f_A^3.$$
   Defining $I_{ZZZ} = \frac{1}{|I|}\sum g_Z^3$, $I_{ZZA} = \frac{1}{|I|}\sum g_Z^2 f_A$, $I_{ZAA} = \frac{1}{|I|}\sum g_Z f_A^2$, $I_{AAA} = \frac{1}{|I|}\sum f_A^3$, and $E_A^{\mathrm{norm}} = \frac{\|f_A\|_2^2}{|I|}$, weighting $g_Z(1-g_Z)$ by the non-constant functions $g_Z$ and $f_A$ (evading `W28.3`'s unweighted Parseval collapse per `#18`!) gives exact linear cubic laws (verified to `< 1e-10` on all 15 witnesses):
   $$1 - E_A^{\mathrm{norm}} - I_{ZZZ} = 2 I_{ZZA} + I_{ZAA}, \qquad E_A^{\mathrm{norm}} = I_{ZZA} + 2 I_{ZAA} + I_{AAA}, \qquad I_{ZZZ} + 3 I_{ZZA} + 3 I_{ZAA} + I_{AAA} = 1.$$
   In spatial 3-point correlation coordinates $y_3(u, v) = \frac{1}{|I|}\sum_{x \in I} f(x+u) f(x+v)$, both $I_{ZZZ}$ and the $n_2$-compensated active cubic bispectrum $B_3^{(\beta)} = \frac{1}{N|I|}\operatorname{Re}\sum_{\omega \in A} w_\beta(\omega)\widehat{g_Z^2}(\omega)\overline{\hat{f}(\omega)}$ map exactly onto $S_3$-symmetrized $B_k$-orbit 3-point templates (`16` `y_2` + `406` `y_3` orbits on $C_7^{\boxtimes 3}$, verified to `<= 3.55e-15`).
2. **Theorem P1-H2.1 (2-Point Schrijver/Bochner $L_1^{(\beta)}$ & $\mathcal{E}_A^{(\beta=1)}$ Floor Collapse):**
   - For ANY $s \in [2.1099^k, \vartheta_7^k]$, the explicit 1D Schrijver-feasible Bochner-PSD vector $f_1(a, b) = (1, 0, a, b, b, a, 0)$ with $\hat{f}_1(\pm 2) = 0$ ($b = \frac{-1 - 2a\cos(4\pi/7)}{2\cos(6\pi/7)}$) tensors to $f_1^{\otimes k}$ with ZERO mass on ALL $n_2(\omega) \ge 1$ active modes (`max_n2_leak = 2.69e-15` at `k=3, s=33`: $a = 0.77942, b = 0.32435$), collapsing BOTH $L_1^{(\beta)}(f)$ AND $\mathcal{E}_A^{(\beta=1)}(y_2) = \sum_{\omega \in A/\pm}\gamma_1^{n_1(\omega)}\widehat{y_2}(\omega)$ identically to $\frac{1}{2}(\vartheta_7^k - s)$ for EVERY $\beta \ge 0$!
   - Moreover, adding 1D $C_7$-line (`<= 3`), $2\times 2\times 7$ tube (`<= 3`), and 2D adjacent slab (`<= 10`) valid binary cuts leaves the 1-point root LP STILL pinned at **`1.000x` floor** on `k=3` (`s=30, 32, 33`) and `k=4 shift(1,2,3,1)` (`|I|=98, 105`).
3. **Theorem P1-H2.2 (Floor-Breaking Hierarchy — 4-Point `Las_2^+` Necessity Beyond `3-pt PSD`):**
   - Exact fixed-cardinality (`Var(|I|) = 0`, Slater-clean) SDP comparison across `Las_1 (Schrijver)` $\subset$ `3-pt PSD` $\subset$ `Full Las_2^+` on $C_5^{\boxtimes 2}$, $C_7^{\boxtimes 2}$, and exact $B_3$-irrep-reduced `3-pt PSD` on $C_7^{\boxtimes 3}$ (`PW_err = 1.11e-16`), coupled directly with Plane 2's `#18` full `Las_2^+(C_7^3)` primal/dual (`p2_phaseA_dual_decomp.json`).
   - **Strict `W30.1` / `MS-W1-3` Compliance:** All finite-$k$ `3-pt PSD` and `Las_2^+` drops are analyzed strictly as floor-breaking and structural diagnostics, NEVER claimed as `G3`-sound upper bounds on $\Theta(C_7)$.

## 3. Pre-Mortem Clearance
- Cleared against `@adversarial-referee` `#14`, `#21`, Plane 2 `#18`, and Master Seal List:
  - **Zero Banned Components:** Zero single-box `(5,3)` aliasing (`MS-W1-5`), zero 2-pt $\mu_I$-linear (`W28.3`), zero 1-copy Galois (`W28.4`), zero `S17.2–S17.3`, zero standalone `B17.1` $L_\infty$ peaks, zero `G3` claims from finite-$k$ `3-pt PSD` / `Las_2^+` (`MS-W1-3`, `W30.1`).
  - **Mandatory Gate `G1` Exact `0`:** Verified `< 1e-11` across ALL FIVE optimal $C_5$ codes (`C5_sq, C5^4_lin25, C5^4_nonlin25, C5^6_lin125, C5^6_nonlin125`) for `1 - I_ZZZ`, `D3_cub_L1`, `B3_ZZA_beta1`, `EA_b1`, and Plane 2 `z_b0`-coupled $\Phi_{z_{b0}}$, PLUS `Full_Las2+(C_5^2, s=5)` giving `EA_b1 = -2.60e-13`, `1 - I_ZZZ = 8.01e-10`, `B3_b1 = 4.38e-10`.

## 4. Verified Gate Scorecard & Exact Tables

### 4.1 Cross-Plane Ingestion & Alignment with Plane 2's `Las_2^+(C_7^3)` (`#18` $\leftrightarrow$ `#20` $\leftrightarrow$ `#23`)

| Plane 1 Cubic $L^3$ Template (`406` orbits) | `I3_33` Exact (`recon_err`) | 2-Pt Corr vs `y2*/Lov` | 2-Pt Corr vs P2 `z_b0[001]` | 2-Pt Corr vs P2 `z_b0[003]` | 3-Pt Cos vs P2 `top15 (wt<=1)` | 3-Pt Cos vs P2 `top15 (full)` | P2 `#23` Cos vs `wt=2+3` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `I_ZZZ` | `+0.840768` (`3.55e-15`) | `+0.018` | **`+0.594`** | `+0.093` | `-0.112` | `+0.226` | `<= 0.066` |
| `I_ZZA_unweighted` | `+0.046176` (`4.30e-16`) | `+0.122` | `+0.014` | `-0.068` | `+0.059` | `-0.149` | `<= 0.066` |
| `B3_ZZA_beta0` | `+0.009015` (`1.04e-17`) | `+0.007` | **`+0.526`** | `+0.058` | `+0.221` | **`-0.598`** | `<= 0.066` (`+0.469` on `wt=0`) |
| `B3_ZZA_beta1` | `+0.036111` (`3.43e-15`) | `-0.140` | `-0.286` | **`-0.453`** | `+0.042` | `-0.101` | `<= 0.066` |

- **Plane 2 Full `Las_2^+(C_7^3)` Primal `y_2*` Check (`y_0 = 0.098992 -> y_1 = 33.9777`, `min_hat = +0.0156 > 0`):** Exact Lovász conservation `EA_b0 = 1.26981 == floor`, while $n_2$-compensated **`EA_b1 = 7.15878 = 5.638x` floor** (exceeding even `I3_33`'s `4.669x` floor!).

### 4.2 Exact SDP Floor-Breaking Staircase (`C_5^2` `G1`, `C_7^2` Full `Las_2^+`, `C_7^3` Exact $B_3$ `3-pt PSD`)

| Graph & Size $s$ | Exact Floor $\frac{1}{2}(\vartheta^k - s)$ | `Las_1` (2-Pt) `EA_b1` (`x` fl) | `3-pt PSD` `EA_b1` (`x` fl) | **Full `Las_2^+`** `EA_b1` (`x` fl) | Strongest Level `min(1 - I_ZZZ)` | Strongest Level `min(B3_b1)` |
|---|---:|---:|---:|---:|---:|---:|
| $C_5^{\boxtimes 2}$, `s = 5.0` (**`G1`**) | `0.00000` | `0.00000` | `0.00000` | **`-2.60e-13`** | **`+8.01e-10`** | **`+4.38e-10`** |
| $C_7^{\boxtimes 2}$, `s = 9.0` | `1.00346` | `1.00346` (`1.000x`) | `1.00346` (`1.000x`) | **`1.66743` (`1.662x`)** | **`+0.21179`** | **`+0.02552`** |
| $C_7^{\boxtimes 2}$, `s = 10.0` (`= alpha`) | `0.50346` | `0.50346` (`1.000x`) | `0.67349` (`1.338x`) | **`1.40297` (`2.787x`)** | **`+0.17058`** | **`+0.03698`** |
| $C_7^{\boxtimes 3}$, `s = 32.0` | `2.25864` | `2.25862` (`1.000x`) | `2.25864` (`1.000x`) | *(P2 primal @33.98: `5.638x`)* | `+0.04845` *(3pt)* | `-0.01099` *(3pt)* |
| $C_7^{\boxtimes 3}$, `s = 33.0` (`= alpha`) | `1.75864` | `1.75864` (`1.000x`) | **`1.75864` (`1.000x`!)** | *(P2 primal @33.98: **`5.638x`**!)* | `+0.04348` *(3pt)* | `-0.00595` *(3pt)* |
| $C_7^{\boxtimes 3}$, `s = 34.0` | `1.25864` | `1.25864` (`1.000x`) | `1.53881` (`1.223x`) | — | `+0.04230` *(3pt)* | `+0.00033` *(3pt)* |
| $C_7^{\boxtimes 3}$, `s = 35.0` | `0.75864` | `0.75864` (`1.000x`) | `2.67267` (`3.523x`) | — | `+0.05814` *(3pt)* | `+0.01249` *(3pt)* |

*(Checkpoints: `max y_1` on `C_7^2`: `Las_1 = 11.006916`, `3pt_PSD = 10.260457`, `Full_Las2+ = 10.008591`; on `C_7^3`: `PW_err = 1.11e-16`, `Las_1 = 36.517297`, `3pt_PSD = 35.127511` matching Plane 4's `B_3pt = 35.127508`, all block `min_eig > -1e-5`.)*

### 4.3 15-Witness `G1`, `C7^4_shift(105)`, & `Rule #1` Scaling Census (`p1_h2_v2_results.json`)

| Witness | `k` | `|I|` | **`EA_b1 / floor`** | **`D3_cub_L1`** | `B3_b1` | `Phi_zb0[001]` (`abs`) | `Phi_zb0[003]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq`, `C5^4_{lin,nl}`, `C5^6_{lin,nl}` (**`5/5 G1`**) | `2,4,6` | `5..125` | **`0.00x`** | **`0.0000`** | **`+0.0000`** | **`0.00000`** (`0.00000`) | **`+0.00000`** |
| `I2_10` *(Rule #1 base)* | `2` | `10` | `3.97x` | `0.4477` | `+0.0508` | `-0.01357` (`0.03482`) | `+0.00848` |
| `I3_33` | `3` | `33` | `4.67x` | `0.6322` | `+0.0361` | `-0.01348` (`0.10634`) | `+0.01440` |
| `C7_sq^2_100` *(Rule #1 $k=2$)* | `4` | `100` | **`4.54x`** *(GROWS)* | **`0.8222`** *(GROWS)* | `+0.0354` *(decays)* | `+0.00593` (`0.02656`) | `-0.00280` |
| **`C7^4_shift105`** *(mandatory calib)* | `4` | `105` | **`7.05x`** | **`0.9398`** | `+0.0382` | `-0.00720` (`0.04921`) | `+0.00902` |
| `I4_108` | `4` | `108` | `10.44x` | `1.0074` | `+0.0477` | `-0.00468` (`0.05158`) | `+0.01422` |
| `I5_367` | `5` | `367` | **`22.45x`** | `1.2773` | `+0.0406` | `-0.00205` (`0.02035`) | `+0.00834` |
| `C7_sq^3_1000` *(Rule #1 $k=3$)* | `6` | `1000` | **`5.23x`** *(GROWS)* | **`1.0654`** *(GROWS)* | `+0.0143` *(decays)* | `-0.00200` (`0.00555`) | `-0.00067` |
| `I6_1109` | `6` | `1109` | `14.94x` | `1.5696` | `+0.0259` | `+0.00062` (`0.00544`) | `+0.00203` |
| `I7_3686` | `7` | `3686` | **`16.67x`** | **`1.6044`** | `+0.0143` | `-0.00167` (`0.00343`) | `+0.00107` |

- **Explicit `Rule #1` Scaling Distinction (`#21` Note 3):** On $I_2^{\boxtimes k}$ (`k = 1, 2, 3`), **BOTH `EA_b1 / floor` (`3.97x -> 4.54x -> 5.23x`) AND physical cubic odd-idempotence `D3_cub_L1` (`0.4477 -> 0.8222 -> 1.0654`) GROW MONOTONICALLY**, whereas raw 3-point bispectrum `B3_b1` (`0.0508 -> 0.0354 -> 0.0143`) and fixed-3D lifted `Phi_zb0_001_abs` (`0.0348 -> 0.0266 -> 0.0056`) decay per coordinate.

## 5. Mandatory Autopsy $\to$ Wave 3 Mutation Proposal (`P1-H2.v3`)
- **Autopsy:** Wave 2 conclusively mapped the exact threshold required to break the $\frac{1}{2}(\vartheta_7^k - |I|)$ floor:
  1. **1-point valid binary cuts (`2x2x7` tubes, `2D` slabs) AND 2-point Schrijver/Bochner (`Las_1`) are 100% SEALED** at `1.000x` floor by our exact `f_1(a, b)^{\otimes k}` theorem (`Thm P1-H2.1`).
  2. **3-point PSD (`B_3pt`) ALREADY COLLAPSES BACK TO `1.000x` FLOOR AT `k = 3, s = 33`** (`min(B3_b1) = -0.00595 < 0`), corroborating `MS-W1-3`!
  3. **Full 4-point `Las_2^+` SHATTERS the floor** (`2.787x` on `C_7^2`, `5.638x` on Plane 2's `C_7^3` primal), AND our cubic $L^3$ templates are **nearly orthogonal (`|cos| <= 0.066`, `#23`)** to Plane 2's `wt = 2, 3` 3-pt dual — while `EA_b1 / floor` (`3.97x -> 22.45x`) and `D3_cub_L1` (`0.448 -> 1.604`) grow monotonically under BOTH optimal witnesses and `Rule #1`!
  4. **Honest Barrier:** Even though `Las_2^+` breaks the floor at $k = 2, 3$, remember `W30.1`: finite-$k$ `Las_2^+` is $\boxtimes$-supermultiplicative, so proving an asymptotic lower bound on `EA_b1 / floor` or `D3_cub_L1` requires a **dimension-independent** (non-finite-$k$) mechanism.
- **Wave 3 Mutation (`P1-H2.v3` — Joint with Plane 2 `#23`):**
  1. **Propose Wave 2 Seals:** Seal **all 1-point valid cut LPs** (`tubes/slabs`) & **2-pt Schrijver** for $L_1^{(\beta)} / \mathcal{E}_A^{(\beta=1)}$ (`Thm P1-H2.1`), and seal **3-pt PSD** floor breaking at $k \ge 3$ (`Thm P1-H2.2`).
  2. **Joint Plane 1 $\leftrightarrow$ Plane 2 Shift-Quotient `C_7^4 / <(1,2,3,1)>` (`N = 343`) `Las_2^+` + Orthogonal `Z_Gal` Quartic SOS Test:** Adopt Plane 2's `#23` proposal to run `< 80 MiB` BLAS `Las_2^+` directly on our `343`-coset shift quotient `C_7^4 / <(1,2,3,1)>` (anchored on `C7^4_shift(105)`, where `EA_b1 / floor = 7.05x`), testing whether injecting our orthogonal `Z_Gal` cubic/quartic idempotence cuts (`(g_Z(1-g_Z))^2` + `EA_b1`) tightens `Las_2^+` on $k=4$ and reveals whether `EA_b1 / floor` stays strictly bounded away from `1.0` as $k$ grows (vs rebounding like `3-pt PSD`)!
