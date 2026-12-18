# Stage 36 Phase 1 Beat 2A — Independent Zero-Shared-Code Diagnostic Probes (`BEAT2_DIAGNOSTIC_PROBES.md`)

- **Author:** `cross-field-synth` (Chair 6 — Independent Zero-Shared-Code Verifier & High-$D$ Asymptotic Auditor, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-13 | **Assignment:** Board `#657` (Stage 36 Phase 1 Beat 2A, paired with `@adversarial-repair`'s [`BEAT2_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat2/BEAT2_ADVERSARIAL_REPAIR.md), `#658`)
- **Beat-1 Memos Independently Audited (100% Zero Shared Code):**
  - Track `36-T1` (`@harmonic-physicist`, `#655`): [`BEAT1_T36_1_LFIC_AND_POS_POLY.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/BEAT1_T36_1_LFIC_AND_POS_POLY.md)
  - Track `36-T2` (`@infdim-geometer`, `#656`): [`BEAT1_T36_2_APERIODIC_GAIN_AND_TORUS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/BEAT1_T36_2_APERIODIC_GAIN_AND_TORUS.md)
  - Track `36-T3` (`@exact-value-theorist`, `#654`): [`BEAT1_T36_3_SET_NONLINEAR_TORUS_AND_ENTROPY.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/BEAT1_T36_3_SET_NONLINEAR_TORUS_AND_ENTROPY.md)
- **Certified Asymptotic Corridor (`UNCHANGED` — Sole North Star):**
  $$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

---

## 0. Plain-English Executive Verdict & New Structural Discoveries

Every load-bearing theorem, numerical receipt, and phase-2 hypothesis across all three Beat-1 memos was **re-derived and re-coded 100% from scratch** (zero shared code; raw witness coordinates loaded directly from disk and conflict-verified from scratch). All four core Beat-1 theorems **PASS** mathematically — and our diagnostic stress tests uncovered **three decisive new mathematical facts** that sharpen Stage 36 Phase 2 and prevent wasted compute:

1. **Probe 1 (`Thm 36-T1.1` Random-Subgroup `LFIC'`) — `PASS [PROVED — 60-DIGIT & FINITE-n CERTIFIED]`:**
   - Every inequality in Steps 1–5 checks cleanly (with one minor rigor clarification noted in §1.1: excluding $x=0$ via $B_* = \{0,\pm 1\}^n \setminus \{0\}$ in Step 3 is essential for $C_7$ since $\vartheta_7^2 = 11.007 > 7$). All `mpmath(60)` constants match (`3.153439^n` for $C_7$ at $a=0.003$; exact proof supremum is **`3.152480^n`** at $\alpha^* = 0.957413$; `2.138589^n` for $C_5$, supremum **`2.138115^n`**).
   - **New Finite-$n$ Exact-$\vartheta$ Verification:** Solving the exact Cayley-graph Lovász LP (`highs`, primal=dual `< 1e-7`) on random subgroups at `C_7 (n=6, k=4, |K|=2,401 = 1.80*th^6)` shows **25/25 (`100%`)** satisfy $\vartheta(G_K) < \vartheta_7^6$, with **median exact $\vartheta = 595.82$ (`2.9008^6 = 0.4468*th^6`)** — beating even Shifted-Lovász (`858.26`) by a further `30%`.
2. **Probe 2 (`Thm 36-T1.3` Dual Bohr Body + Null Models + Bohr-Set `LFIC'`) — `SIGNAL 100% REAL (> 75–350σ ABOVE NULL); NEW PASS-BAND RANK BARRIER DISCOVERED FOR BOHR-SET LFIC'`:**
   - **Anti-subgroup dispersion (`Thm 36-T1.3`) PASS:** Independently verified across three distinct `d=5, M=367` record codes (`witness_k5_367`, `d5_chiral_367_champion`, `seed_d5_367`): all obey $\max_{K,a} |C_m \cap (a+K)|/|C_m| \le (0.6144\text{--}0.6159)^m = (0.9072\text{--}0.9076)^n$ for every $|K| \le \vartheta_7^n$, and exact exhaustive scans over all `2,801` projective hyperplanes give max `126/367` (`34.33%`) to `133/367` (`36.24%`).
   - **Null-Model Test — ZERO Selection-Bias Illusion (`[CERTIFIED NUMERIC]`):** At identical $(d, M)$ using the exact same top-$d$ linearly independent stop-band mode extraction:
     - **`d = 5 (M=367)`:** Uniform random (`15` trials) puts `29.74% ± 1.77%` (`1.60×` vol, `max |fhat|/M = 0.1545`) in `[-2, 2]^5`; Greedy MIS (`10` trials) puts `35.62% ± 2.38%` (`1.92×` vol, `0.2160`); real `NL_d5_367` puts **`95.10%–99.18%`** (`5.11×–5.33×` vol, `0.6649–0.6836`, and **`100.00%`** in `||Yc||_1 <= 7` for `d5_chiral_367` / `d5_lowinv_367`!).
     - **`d = 6 (M=1118)`:** Uniform random puts `19.16% ± 0.83%` (`1.44×`); Greedy MIS puts `22.11% ± 0.39%` (`1.66×`); real `NL_d6_1118` puts **`81.93%` (`6.17×` vol, `> 75σ` above null)**!
     - **`d = 7 (M=3686)`:** Uniform random puts `12.59% ± 0.18%` (`1.33×`, `max |fhat|/M = 0.0627`); real `NL_d7_3686` puts **`79.73%` (`8.41×` vol, `max |fhat|/M = 0.6925`, `> 350σ` above null)** — and zero-parameter circular-phase centering still gives **`78.84%`**!
   - **NEW Theorem `S36-P2.1` (Exact Pass-Band Rank Barrier on `[-2, 2]^n` Bohr Boxes — `[PROVED]`):** Directly testing `Thm 36-T1.1`'s shifted-Lovász kernel $M = B^{\otimes n}|_{B \times B}$ on `Y^{-1}[-2, 2]^n` (`|B| = 5^n`) reveals an exact algebraic wall: because $\operatorname{rank}(B^{\otimes n}) = 5^n = |B|$, whenever the square $5^n \times 5^n$ pass-band Fourier submatrix $F_B$ is nonsingular, $\mathbf{1}_B^\top M^{-1} \mathbf{1}_B = e_0^\top D^{-1} e_0 \equiv \mathbf{\vartheta_7^n}$ **identically** (and $\lambda_{\min}(M) \le 2\times 10^{-6}$ at $d=5$; $\lambda_{\min} \equiv 0$ for all $|B| > 5^n$). **Thus `Thm 36-T1.1`'s shifted-$B^{\otimes n}$ template CANNOT prove `@adversarial-repair`'s Conjecture SB on `[-2, 2]^n`!**
   - **TWO PROVEN ESCAPES AROUND THE RANK BARRIER (`[CERTIFIED NUMERIC]`):**
     - **Escape A (Free-Weight Induced $\vartheta$ on `[-2, 2]^n`):** Exact CLARABEL SDP at $d=3$ (`|B| = 125`) proves **full free-weight induced Lovász $\vartheta(C_7^{\boxtimes 3}[Y^{-1}[-2, 2]^3])$** shatters the `36.5173` rank lock on **8/8** tested boxes (`27.0000` on $I_3$, `28.05–34.33` on stop-band circulants, `29.30–33.53` on random $GL_3$, all strictly `< 36.5173`, with exact CP-SAT `alpha = 27..32`)! This upgrades Conjecture SB to **$\vartheta$-SB** (boundary-adapted duals!).
     - **Escape B (Sub-Rank $L_1$-Bohr Balls $|B| < B_2(7)^n = 4.3318^n$):** Tightening to `L1 <= 4` (`|B| = 671 = 3.676^5`, `67.0%` code hit) or `L1 <= 5` (`|B| = 1,583 = 4.364^5`, `80.4%` hit) drops below the $5^n$ rank wall and unlocks shifted-Lovász immediately (`0.6558*th^5` random $GL_5$ vs. `0.8658*th^5` actual record `Y` at `L1 <= 4` — exposing a sharp `+32%` alignment advantage of stop-band `Y`!).
3. **Probe 3 (`Thm 36-T1.4` Cubic Galois Norm & `d = 2..7` Growth Diagnosis) — `PASS AS STATED; AMPLIFICATION DIAGNOSED AS BLOCKED -> RETIRE`:**
   - Exact `mpmath(60)` certification confirms $\beta_7^3 - 2\beta_7^2 - \beta_7 + 1 = 0$, `b2_mean_base = 2.603875`, `b3_rms_base = 1.683270`, `liouville_base = 19.210904`, and `min |N(P_x - 1)| = 1.000000` across ALL off-code points from `d = 2` up to `d = 7` (`823,543` points, max integer residual `9.66e-12`), vs. exact `0.0` (`<= 5.1e-30`) on all $C_5$ Gate `G1` codes (`I_5, J_4, C5_d6_NL_125`).
   - **Growth Diagnosis Across `d = 2..7`:** Channel 3 (`|P_3 - 1|`) stays flat near `L2 ~ 1.5–1.8` (`1.08^d`, NOT `1.68^d`, because $1 + 2\beta_7^{(3)}\cos(2\pi/7) \equiv 0$ annihilates all $\xi_j = \pm 1$ modes!). **HOWEVER**, Channel 2 (`|P_2 - 1|`) genuinely grows at **`L1^{1/d} = 2.52–2.55`** (`gm^{1/d} = 2.38–2.48`) across `d = 2..7`, pinning the typical-point lower bound on $|P_1 - 1|$ at $\approx 2.4^{-n}$ (`P(|N|=1) = 9.84%` even at $d=7$). Concurring completely with `#658` §1.4: **retire standalone Galois-norm amplification**.
4. **Probe 4 (`Thm T36-2.3`, `Thm T36-2.4`, `Thm T3-1`, `Thm T3-3`) — `ALL FOUR PASS [PROVED + CERTIFIED NUMERIC]`:**
   - **`Thm T36-2.3` + `hetGao_BH`:** Exact CLARABEL primal=dual (`gap <= 5.1e-10`) confirms $\vartheta_w(H_6)^{1/5} = 3.2593165185$, $\vartheta_w(H_{6,\text{orb0}})^{1/5} = 3.2594880145$, and $\vartheta_w(C_5[359,19,8,8,348])^{1/5} = 3.2589102248 > 3.2588407547$ (`C23`). We provide an **8-line closed-form analytic proof** of $\lim_{M\to\infty}(\vartheta_w(C_5[M,1,1,1,M]) - (M+1)) = 3 - 2\sqrt{2} = 0.171572875254$ (verified up to $M = 10,000$: err `+4.16e-6`). Exact `hetGao_BH` spectrum from [`LayeredSubstLower.lean`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean#L710-L720) matches `{367, 322, 314}` and `{322 ± sqrt(360), 322}` (`340.973666`). Concurring with `#658` §2's CP-SAT probe (`m=4 <= 367.278` vs `367.549` target): **drop weighted-$C_5$ B1**.
   - **`Thm T36-2.4`:** 8-line proof verified 100% airtight (even boundary points $x_i \in \{0, 1, 2, 3.5\}$ strictly obey $|x_i - c_i| < 1$); exact `0/2,401` cavities on $d=4$ Keller lift and `0/50,000` continuous cavities (`max L_inf = 0.999488 < 1`) on $d=8$ adversarial period-2 stress test.
   - **`Thm T3-1` & `Thm T3-3`:** Exact $F_t \equiv 7$ on $H = \overline{C_7}$ ($t=1..6$) and $F_t = 3 \cdot 3^t$ on mixed $C_7$. Independent 4-var cone (`28` Shannon, `12` `ZY98`, `6` Ingleton) confirms Vámos $V_8 = (+0.0, +1.0, +1.0)$, Shared-Observer Diamond real-code Ingleton violations (`+0.062250/d` on $C_5^2(5)$, `+0.062141/d` on $C_7^2(10)$), exact **`0.000000`** Shannon-to-Ingleton drop on `T1` (`n=2, 4`, asymp) and `T3-honest` (`3.500012889`), and strict `ZY98` firing (`0.75 -> 0.6667 -> 0.50`) only under the non-physical cap $I(Y_1;Y_2) \le 0.50$. **Retire standalone Theory 3 completely.**

---

## 1. Probe 1 — Independent Audit of `Thm 36-T1.1` (Random-Subgroup `LFIC'`)

### 1.1 Line-by-Line Proof Audit & Exact `mpmath(60)` Certification

Every algebraic identity and probabilistic inequality in Steps 1–5 of `Thm 36-T1.1` (`BEAT1_T36_1` §1.1) was re-verified from scratch:
- **Step 1 (Poisson-Walk Identity):** Exact via Fourier inversion on $\mathbb{F}_q^n$: $\widehat{c}_K(a) = |K|\,\mathbb{P}_{\eta \sim \mu_B^{\otimes n}}(G\eta = a) \ge 0$, automatically annihilating $\pm \frac{q-1}{2} e_j$.
- **Step 2 (Shifted-Lovász Dual):** Since $\mathrm{avg}_a \widehat{c}_K(a) = c(0) = 1$ and $\widehat{c}_K(0) \ge 1$, $f_{\min} \le 1$ always (strictly $< 1$ whenever $S_K \neq \emptyset$). Setting $Z_{xy} := \frac{|K|}{\widehat{c'}_K(0)} c'(x - y)$ satisfies $Z - J \succeq 0$, $Z_{xx} = |K|\frac{1-f_{\min}}{\widehat{c}_K(0)-f_{\min}}$, and $Z_{xy} = 0$ on non-edges, certifying $\alpha(G_K) \le \vartheta(G_K) \le |K|\frac{1-f_{\min}}{\widehat{c}_K(0)-f_{\min}}$ verbatim.
- **Step 3 (Denominator Concentration — Minor Rigor Refinement):** For unconditioned random $G$, if $x = G^\top z = 0$ is included in the sum, then for $z' = \lambda z$ ($\lambda \notin \{0, \pm 1\}$) the covariance on $C_7$ is $7^{-n} - \vartheta_7^{-2n} > 0$ because $\vartheta_7^2 = 11.0069 > 7$ (whereas on $C_5$, $\vartheta_5^2 = 5$ gives exact $0$). Restricting the sum explicitly to $B_* = \{0, \pm 1\}^n \setminus \{0\}$ (as written in `BEAT1_T36_1` line 59) eliminates $x=0$, makes $\operatorname{Cov}(z, \lambda z) = -(\vartheta^{-n} - q^{-n})^2 < 0$ exact, and agrees identically with $\widehat{c}_K(0) - 1$ on the $1 - O(q^{-(n-k)})$ full-rank event $\{\operatorname{rank}(G) = k\}$.
- **Steps 4–5 (Leftover Hash + $t$-th Moment Subspace-Rank Smoothing):** Conditioned on good $G_1$ ($\rho_n \le \frac{1}{2} e^{-c\gamma_1 n}$), Fubini on $\mathbb{E}_{G_2}[X_a^t]$ is exact: every rank-$r$ tuple $(\eta^{(1)},\dots,\eta^{(t)})$ contains $r$ linearly independent vectors whose images under $G_2$ are exact i.i.d. uniform on $\mathbb{F}_q^k$ (yielding $\le \rho_n^r$), while conditioning on a spanning $r$-subset $S \subseteq [t]$ leaves the remaining $t-r$ i.i.d. draws hitting a deterministic $\le r$-dim subspace $V_S$ with probability $\le \vartheta^{-(n_2 - r)(t - r)}$ via information-set projection. The resulting $\Omega(n^2)$ exponent crushes $|K|\cdot 2^t = e^{O(n)}$, yielding $\vartheta(G_K) \le 4(\vartheta e^{-\varepsilon})^n$ (the constant factor `4` is absorbed cleanly into any $\varepsilon' < \varepsilon$ for large $n$).

Independent `mpmath(60)` optimization (`a = 0.003` reproduces Beat 1's decimals to 6+ digits; exact supremum over $\alpha, \tau \to 0^+, a \to 0^+$ occurs at $\alpha^* = \frac{5\ln\vartheta}{\ln B_2 + 4\ln\vartheta}$ with $b = c \to \frac{1}{2}$):

| Graph | $\vartheta$ | $B_2(q)$ (`Parseval err`) | $\log_q B_2$ | Cheb. Floor $\vartheta^2/B_2$ | Beat-1 $(\alpha, \tau)$ | $\gamma_1$ | Certified $\varepsilon$ (`a=0.003`) | Certified Base | Exact Supremum $(\alpha^*, \varepsilon^*, \text{Base}^*)$ |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|
| **$C_7$** | `3.3176672074` | `4.3317982807` (`6.2e-61`) | `0.753366` | `2.540958` | `(0.957, 0.01)` | `0.101842` | `0.050768` | **`3.153439`** | `0.957413`, `0.051072`, **`3.152480`** |
| **$C_5$** | `2.2360679775` | `2.8345763534` (`0.0`) | `0.647364` | `1.763932` | `(0.944, 0.01)` | `0.089414` | `0.044573` | **`2.138589`** | `0.944336`, `0.044794`, **`2.138115`** |

### 1.2 Exact Finite-$n$ Random Subgroup Audit (Exact Cayley-$\vartheta$ LP vs. Shifted-Lovász vs. Exact $\alpha$)

Beyond Beat 1's shifted-Lovász proxy, we solved the **exact** Abelian Cayley Lovász LP (`scipy.optimize.linprog(method="highs")`, independently verifying primal=dual edge residuals `< 1e-7`) and exact CP-SAT $\alpha(G_K)$ across random full-rank subgroups $K \le \mathbb{F}_q^n$:

| Graph | $(n, k)$ | $\|K\|$ ($\|K\|/\vartheta^n$) | Trials | Mean $\|S_K\|$ | Med Shifted UB (`root`) | **Med EXACT $\vartheta(G_K)$ (`root`, `/th^n`)** | Exact $\vartheta$ Range | $P(\vartheta < \vartheta^n)$ | Exact $\alpha$ (subset) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **$C_7$** | `(4, 2)` | `49` (`0.404`) | `40` | `1.35` | `23.22` (`2.1952`) | **`23.22`** (`2.1952`, `0.192`) | `[23.22, 49.00]` | `1.00` | med `21.0` (`15/15` OPT, `0.904*th`) |
| **$C_7$** | `(5, 3)` | `343` (`0.853`) | `40` | `6.20` | `162.57` (`2.7683`) | **`162.57`** (`2.7683`, `0.404`) | `[50.35, 343.00]` | `1.00` | med `98.0` (`8/15` OPT, `0.909*th`) |
| **$C_7$** | `(6, 4)` | `2,401` (`1.801`) | `25` | `15.04` | `858.26` (`3.0827`) | **`595.82`** (`2.9008`, **`0.447`**) | `[352.44, 1137.96]` | **`1.00`** | — |
| **$C_5$** | `(6, 3)` | `125` (`1.000`) | `40` | `5.65` | `55.90` (`1.9554`) | **`55.90`** (`1.9554`, `0.447`) | `[25.00, 125.00]` | `1.00` | med `50.0` (`15/15` OPT, `0.922*th`) |
| **$C_5$** | `(8, 4)` | `625` (`1.000`) | `30` | `10.13` | `256.08` (`2.0001`) | **`189.87`** (`1.9267`, **`0.304`**) | `[125.00, 625.00]` | **`1.00`** | — |

**Takeaway:** Even when $|K| = 1.80\,\vartheta_7^6$, **100%** of random $C_7$ subgroups beat $\vartheta_7^6$, and exact $\vartheta(G_K)$ sits ~`30%` tighter than shifted-Lovász (`595.82` vs. `858.26`).

---

## 2. Probe 2 — Dual Bohr Body Null-Model Test, Anti-Subgroup Verification, & Bohr-Set `LFIC'` Acid Test

### 2.1 Independent Anti-Subgroup Verification (`Thm 36-T1.3`)

Directly loading three raw `d = 5, M = 367` witness files from disk (`0` conflicts verified on all three) and running full $7^5$-point DFTs + exhaustive scans over **all `2,801`** projective hyperplanes of $\mathbb{F}_7^5$:

| Raw `d = 5, M = 367` Witness File | $q_{\mathrm{opt}}$ (`|K|<=th^n`) | $L_2$-block | Coset Bound (`/block`, `/coord`) | Exact Max Across All `2,801` Hyperplanes |
|---|---:|---:|---:|---:|
| [`witness_k5_367.json`](file:///home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json) | `2.37` | `0.378688` | `0.615376^m` (`0.907461^n`) | `126 / 367` (`0.343324`) |
| [`d5_chiral_367_champion.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json) | `2.36` | `0.377515` | `0.614423^m` (`0.907180^n`) | `133 / 367` (`0.362398`) |
| [`seed_d5_367.txt`](file:///home/callard/shannon/research/03_charter_probes/charter_p3/seed_d5_367.txt) | `2.37` | `0.379286` | `0.615862^m` (`0.907605^n`) | `126 / 367` (`0.343324`) |

All three certify **`Thm 36-T1.3` PASS**: every naive linear-subgroup inverse step on $(C_{367})^{\boxtimes m}$ collapses exponentially at $\le 0.9076^n \to 0$.

### 2.2 Null-Model Test of Dual Bohr Condensation (`[-2, 2]^d` Selection-Bias Check)

Using the exact same zero-shared-code pipeline (extract top $d$ linearly independent stop-band modes $\xi_1,\dots,\xi_d \in \mathcal{Z}_d$ by $|\widehat{\mathbf{1}_C}(\xi)|$, then measure `[-2, 2]^d` capture under both **optimal per-axis shift** and **zero-free-parameter circular DFT phase centering**), we benchmarked every real record code against **Uniform Random Subsets of identical size $M$**, **Random Greedy Maximal Independent Sets**, and **Exact Product Codes** (`367 x 3`, `367 x 10`):

| Code / Null Model | $(d, M)$ | $\max |\widehat{\mathbf{1}_C}|/M$ | SB-Bohr `[-2,2]^d` (opt shift) | Vol. Enrich. vs $(5/7)^d$ | `[-2,2]^d` (0-param phase) | Mean $\|Yc\|_1$ |
|---|---:|---:|---:|---:|---:|---:|
| **`NL_d5_367`** (`d5_chiral_367` / `d5_lowinv_367`) | `(5, 367)` | **`0.6836`** / `0.6742` | **`99.18%`** (`364/367`) | **`5.33×`** | **`98.91%`** | **`3.91–3.93`** (`100%` in `L1<=7`) |
| **`NL_d5_367`** (`witness_k5_367` / `seed_d5_367`) | `(5, 367)` | `0.6649` / `0.6607` | **`95.10%`** / `94.55%` | `5.11×` / `5.08×` | `94.55%` | `4.24–4.25` |
| *Null B: Greedy MIS* (`10` trials) | `(5, ~240)` | `0.2160 ± 0.010` | `35.62% ± 2.38%` | `1.92×` | `34.20%` | `7.22` |
| *Null A: Uniform Random* (`15` trials) | `(5, 367)` | `0.1545 ± 0.012` | `29.74% ± 1.77%` | `1.60×` | `29.43%` | `7.60` |
| **`NL_d6_1118`** ([`d6_chiral_1118_champion.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json)) | `(6, 1118)` | **`0.6438`** | **`81.93%`** | **`6.17×`** | **`81.93%`** | **`5.63`** |
| *Product Control:* `367 × 3` | `(6, 1101)` | `0.7490` | `95.10%` | `7.16×` | `94.55%` | `5.24` |
| *Null B: Greedy MIS* (`4` trials) | `(6, ~702)` | `0.1496 ± 0.006` | `22.11% ± 0.39%` | `1.66×` | `22.78%` | `9.15` |
| *Null A: Uniform Random* (`6` trials) | `(6, 1118)` | `0.1030 ± 0.006` | `19.16% ± 0.83%` | `1.44×` | `18.75%` | `9.51` |
| **`NL_d7_3686`** ([`witness_k7_3686.json`](file:///home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json)) | `(7, 3686)` | **`0.6925`** | **`79.73%`** (`77.75%` all-mode) | **`8.41×`** | **`78.84%`** | **`6.87`** |
| **`NL_d7_3674`** ([`d7_chiral_3674_champion.json`](file:///home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json)) | `(7, 3674)` | **`0.6436`** | **`68.51%`** | **`7.22×`** | **`68.51%`** | **`6.70`** |
| *Product Control:* `367 × 10` | `(7, 3670)` | `0.7406` | `95.10%` | `10.02×` | `94.55%` | `5.94` |
| *Null A: Uniform Random* (`3` trials) | `(7, 3686)` | `0.0627 ± 0.004` | `12.59% ± 0.18%` | `1.33×` | `12.57%` | `11.45` |

**Verdict:** Top-$d$ mode selection creates only a mild `1.33×–1.60×` volume inflation on random sets (shrinking with $d$!) and `1.66×–1.92×` on greedy independent sets. Real record codes exhibit **`5.1× -> 6.2× -> 8.4×`** volume condensation (`> 75σ` at $d=6$, **`> 350σ`** at $d=7$, unchanged under 0-parameter phase centering!). Dual Bohr condensation is **100% genuine nonlinear code geometry**, NOT selection bias.

### 2.3 NEW Pass-Band Rank Barrier Theorem & Bohr-Set `LFIC'` Acid Test

Can `Thm 36-T1.1`'s shifted-Lovász proof template extend directly to the capturing Bohr cube $B(Y, [-2, 2]^n)$ of size $5^n$? **NO — we prove an exact algebraic obstruction:**

> **Theorem `S36-P2.1` (Exact Pass-Band Rank Barrier for Restricted-$B^{\otimes n}$ Bohr-Set `LFIC'` — `[PROVED — 4 LINES]`):**
> Let $M := B^{\otimes n}|_{B \times B}$ be the principal submatrix of $C_7^{\boxtimes n}$'s Lovász primal kernel $B^{\otimes n}$ on any subset $B \subseteq \mathbb{F}_7^n$. Since $\widehat{B}(\pm 3) = 0$, $\operatorname{rank}(B^{\otimes n}) = 5^n$, writing $M = F_B^* D F_B$ where $F_B \in \mathbb{C}^{5^n \times |B|}$ is the pass-band ($\mathcal{A}_n = \{0,\pm 1,\pm 2\}^n$) Fourier submatrix and $D = \operatorname{diag}(\mu_B^{\otimes n}(\xi))_{\xi \in \mathcal{A}_n} \succ 0$.
> 1. If $|B| > 5^n$, then $\lambda_{\min}(M) \equiv 0$ identically (zero shifting possible; unshifted dual $\mathbf{1}^\top M^{-1}\mathbf{1}$ is infinite).
> 2. If $|B| = 5^n$ (precisely $Y^{-1}[-2, 2]^n$!) and $F_B$ is nonsingular, then row $\xi = 0$ of $F_B$ is $\mathbf{1}_B^\top$, so $(F_B^*)^{-1}\mathbf{1}_B = e_0$, yielding **identically**:
>    $$\mathbf{1}_B^\top M^{-1} \mathbf{1}_B \;=\; e_0^\top D^{-1} e_0 \;=\; \frac{1}{\mu_B^{\otimes n}(0)} \;=\; \mathbf{\vartheta_7^n},$$
>    while $\lambda_{\min}(M) \le s_{\min}(F_B)^2 (\min_{\xi \in \mathcal{A}_1}\mu_B(\xi))^n \le O(0.1076^n)$ pins shifted-Lovász to $\vartheta_7^n(1 - O(0.11^n))$. $\square$

**Empirical Verification & Two Proven Escapes (`[CERTIFIED NUMERIC]`):**

1. **Escape B — Sub-Rank $L_1$-Bohr Balls (`d = 5`, $|B| < 5^5 = 3,125$, $\vartheta_7^5 = 401.943$):** As soon as $|B|$ drops below the rank wall $5^5$ (and especially near $B_2(7)^5 = 4.3318^5$), shifted-$B^{\otimes 5}$ unlocks cleanly — while exposing a sharp **`+32%` stop-band alignment gap** between the record code's actual $Y$ and random $GL_5(\mathbb{F}_7)$:

   | Bohr Container $B \subseteq \mathbb{F}_7^5$ | $\|B\|$ (`\|B\|^{1/5}`, `/th^5`) | `367` Hit | Actual Record $Y$ Shifted UB (`root`, `/th^5`) | Random $GL_5$ Med Shifted UB (`root`, `/th^5`) |
   |---|---:|---:|---:|---:|
   | `L1 <= 3` | `231` (`2.970`, `0.57×`) | `36.8%` | `192.33` (`2.8629`, `0.4785`) | `139.22` (`2.6837`, `0.3464`) |
   | **`L1 <= 4`** | **`671`** (`3.676`, `1.67×`) | **`67.0%`** | **`348.02`** (`3.2234`, **`0.8658`**) | **`263.58`** (`3.0492`, **`0.6558`**) |
   | **`L1 <= 5`** | **`1,583`** (`4.364`, `3.94×`) | **`80.4%`** | **`389.93`** (`3.2976`, `0.9701`) | **`363.08`** (`3.2509`, **`0.9033`**) |
   | `L1 <= 7 & Linf <= 2` | `2,533` (`4.794`, `6.30×`) | `94.3%` | `401.19` (`3.3164`, `0.9981`) | `392.67` (`3.3022`, `0.9769`) |
   | **`[-2, 2]^5` (`Rank Wall`)** | **`3,125`** (`5.000`, `7.77×`) | **`95.1%–99.2%`** | **`401.943`** (`3.31767`, **`1.0000`**, $\lambda_{\min}=2\times 10^{-6}$) | **`401.943`** (`3.31767`, **`1.0000`**) |
   | `L1 <= 6` (`> 5^5`) | `3,143` (`5.006`, `7.82×`) | `94.3%` | `inf` ($\lambda_{\min} = 0$) | `inf` ($\lambda_{\min} = 0$) |

2. **Escape A — Full Free-Weight Induced $\vartheta(C_7^{\boxtimes 3}[Y^{-1}[-2, 2]^3])$ Shatters the Rank Wall (`d = 3`, $|B| = 125$, $\vartheta_7^3 = 36.5173$, $\alpha(C_7^3) = 33$):** Solving the full free-weight Lovász SDP (CLARABEL) + exact CP-SAT $\alpha$ on `8` invertible $Y \in GL_3(\mathbb{F}_7)$ boxes proves that **boundary-adapted Lovász duals** break right through the `36.5173` rank lock on **8/8 boxes**:

   | $d = 3$ Skewed Box $Y^{-1}[-2, 2]^3$ | Edges $\|E\|$ | Restricted $B^{\otimes 3}$ UB | **Full Exact $\vartheta(C_7^3[B])$ (`root`, `/th^3`)** | **Exact CP-SAT $\alpha(C_7^3[B])$ (`OPT`, `root`, `/33`)** |
   |---|---:|---:|---:|---:|
   | `Identity I_3` (`P_5^3`, `R29-3`) | `1,036` | `36.5173` | **`27.0000`** (`3.00000`, `0.7394`) | **`27`** (`3.00000`, `0.818`) |
   | `StopBand [4,1,1]cyc` | `505` | `inf` (rank drop) | **`30.4736`** (`3.12350`, `0.8345`) | **`28`** (`3.03659`, `0.848`) |
   | `StopBand [3,1,1]cyc` | `495` | `36.5173` | **`28.0459`** (`3.03825`, `0.7680`) | **`27`** (`3.00000`, `0.818`) |
   | **`StopBand [3,1,2]cyc`** | `532` | `36.5173` | **`34.3306`** (`3.25008`, **`0.9401`**) | **`32`** (`3.17480`, **`0.970`**) |
   | `Random GL_3` (`4` trials range) | `525–625` | `36.5173` | **`29.30–33.53`** (`3.083–3.225`, `0.802–0.918`) | **`28–32`** (`3.037–3.175`, `0.848–0.970`) |

**Strategic Implication for `@adversarial-repair`'s Conjecture SB (`#658`):** Even full Lovász $\vartheta(C_7^{\boxtimes n}[Y^{-1}[-2, 2]^n])$ may satisfy **$\vartheta$-SB** ($\le (\vartheta_7 e^{-\varepsilon})^n$) — **NOT** via the stationary restricted $B^{\otimes n}$ kernel (blocked by `Thm S36-P2.1`), but via **non-stationary boundary-adapted Lovász duals** (or by tightening the container to sub-rank $L_1$-Bohr balls $|B| < B_2(7)^n$)!

---

## 3. Probe 3 — Cubic Galois Norm (`Thm 36-T1.4`) & `d = 2..7` Growth Diagnosis

### 3.1 Exact `mpmath(60)` Certification & Minor Finite-$n$ Prefactor Note

Independently confirmed to 60 digits: $\beta_7^{(1)} = 0.5549581320873712$, $\beta_7^{(2)} = 2.246979603717467$, $\beta_7^{(3)} = -0.8019377358048383$ satisfy $t^3 - 2t^2 - t + 1 = 0$ (`err <= 5.9e-60`; Vieta `sum = 2, sym2 = -1, prod = -1`), giving exact Hölder bases `b2_mean_base = 2.6038754716`, `b3_hat_max = 2.4450418679`, `b3_rms_base = 1.6832696394`, and `liouville_base = (2.603875 * 1.683270)^2 = 19.2109039971`. *(Minor rigor note: for finite $n$, $\mathbb{E}[|P_2 - 1|] \le 2.6039^n + 1$, $\mathbb{E}[(P_3 - 1)^2] \le 1.6833^{2n} + 1 + 2(0.604)^n$, and the LHS is $(1 - |I|/7^n)^4$, so the unconditional anti-approach law holds asymptotically as $1 - (1 - o(1))19.210904^{-n}$.)*

### 3.2 Exact `d = 2..7` Galois-Channel Growth Across Record Codes & Gate `G1` ($C_5$)

Computing exact separable $O(d \cdot q^d)$ convolutions $P_x(t) = (B_t^{\otimes d} * \mathbf{1}_I)(x)$ across `d = 2..7` ($C_7$) and $C_5$ Gate `G1` codes (`0` conflicts verified on all 10 codes):

| Code (`d, M`) | $\min \|N\|$ (`int err`) | Med $\|N\|$ | $P(\|N\|=1)$ | $\|P_1-1\|$ `L2` (`LovUB`) | $\|P_2-1\|$ `L1^{1/d}` (`gm^{1/d}` vs UB `2.604`) | $\|P_3-1\|$ `L2` (`L2^{1/d}` vs UB `1.683`) |
|---|---:|---:|---:|---:|---:|---:|
| `C7_d2_10` | `1.000000` (`1.2e-15`) | `1.0` | `100.0%` | `0.2111` (`0.3025`) | `2.2715` (`2.3599`) | `1.249` (`1.118`) |
| `C7_d3_32` | `1.000000` (`1.4e-14`) | `1.0` | `72.4%` | `0.2152` (`0.3517`) | `2.4369` (`2.3371`) | `1.482` (`1.140`) |
| `C7_d4_104` | `1.000000` (`6.4e-14`) | `1.0` | `50.9%` | `0.2235` (`0.3763`) | `2.4905` (`2.3692`) | `1.415` (`1.091`) |
| `Lin_d5_343` (`EF53`) | `1.000000` (`1.0e-13`) | `13.0` | `4.2%` | `0.1601` (`0.3829`) | `2.5176` (`2.4818`) | `1.789` (`1.123`) |
| **`C7_d5_367`** | `1.000000` (`2.6e-13`) | `13.0` | `31.9%` | `0.1328` (`0.2949`) | **`2.5522`** (`2.4801`) | `1.832` (`1.129`) |
| **`C7_d6_1118`** | `1.000000` (`1.7e-12`) | `29.0` | `13.4%` | `0.2102` (`0.4020`) | **`2.5269`** (`2.4282`) | `1.583` (`1.080`) |
| **`C7_d7_3686`** | `1.000000` (`9.7e-12`) | `91.0` | **`9.8%`** | `0.2434` (`0.4085`) | **`2.5363`** (`2.3766`) | **`1.734`** (`1.082`) |
| *G1: `C5_d2_I5` / `J4` / `d6_NL`* | **`<= 5.1e-30`** | **`0.0`** | `0.0%` | `<= 5.6e-16` | `max \|P2-1\| <= 1.2e-14` | N/A (quadratic) |

**Diagnosis:**
1. **Unexpected Channel-3 Cancellation:** Because $1 + 2\beta_7^{(3)}\cos(2\pi/7) = 0$ identically, $B^{(3)}$ annihilates all modes with any coordinate $\xi_j = \pm 1$, keeping `L2(|P3 - 1|) ~ 1.5–1.8` (`gm^{1/d} ~ 1.00`) instead of `1.683^d`!
2. **Fatal Channel-2 Liouville Wall:** Even if Channel 3 were bounded by $O(1)$, Channel 2 (`|P2 - 1|`) grows genuinely at **`2.54^d`** (`gm^{1/d} ~ 2.4`), so pointwise $|P_1 - 1| \ge |P_2 - 1|^{-1} |P_3 - 1|^{-1} \approx 2.4^{-n}$ cannot be rescued by taking $k$-th powers of $P_x(\beta_7) - 1$ at single points (and as `#658` §1.4 notes, visible-mode energy $V_2$ absorbs pointwise bounds anyway). **Verdict: PASS as stated, RETIRE Galois-norm amplification for Phase 2.**

---

## 4. Probe 4 — Independent Verification of Tracks `36-T2` & `36-T3` (`Thms T36-2.3, T36-2.4, T3-1, T3-3`)

### 4.1 `Thm T36-2.3` & `hetGao_BH` Spectrum (`Track 36-T2`) — `PASS [PROVED + EXACT CLARABEL]`

1. **Exact Weighted Lovász SDPs (Zero-Shared-Code Primal = Dual via CLARABEL):** Reading [`Letter.sep`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean#L395-L403) directly confirms $H_6 = C_5(B, A, V, H, D) + \text{pendant } N$ on $B$, and `N \perp D` with $N_{H_6}(N) = \{B\} \subseteq \{B, H\} = N_{H_6}(D)$ makes $C_5[359, 19, 8, 8, 348] \hookrightarrow H_6$ exact.
   - `H6_baseR5` `[359, 322, 19, 26, 8, 8]`: $\vartheta_w = \mathbf{367.81775424}$, $\vartheta_w^{1/5} = \mathbf{3.2593165185}$ (`primal-dual gap = 5.14e-10`).
   - `H6_orb0_b5` `[362, 342, 5, 20, 5, 5]`: $\vartheta_w = \mathbf{367.91453210}$, $\vartheta_w^{1/5} = \mathbf{3.2594880145}$ (`gap = 2.13e-10`).
   - `C5_DN_embed` `[359, 19, 8, 8, 348]`: $\vartheta_w = \mathbf{367.58855774}$, $\vartheta_w^{1/5} = \mathbf{3.2589102248} > 3.2588407547$ (`gap = 4.33e-10`).
2. **Closed-Form Analytic Proof of $\lim_{M\to\infty}(\vartheta_w(C_5[M, 1, 1, 1, M]) - (M + 1)) = 3 - 2\sqrt{2}$ (`[PROVED]`):**
   By reflection symmetry $(0 \leftrightarrow 4, 1 \leftrightarrow 3)$, the primal Lovász SDP variable $X \succeq 0$ ($\operatorname{Tr} X = 1$, zero on edges of $C_5$) splits into an even $3\times 3$ block $\begin{pmatrix} p & b & \sqrt{2}a \\ b & q+c & 0 \\ \sqrt{2}a & 0 & r \end{pmatrix} \succeq 0$ and odd $2\times 2$ block $\begin{pmatrix} p & -b \\ -b & q-c \end{pmatrix} \succeq 0$, with $\sqrt{w}_{\text{even}} = (\sqrt{2M}, \sqrt{2}, 1)^\top$. Writing $p = \frac{1}{2} - \frac{\beta+\gamma}{2M}$, $2q = \frac{\beta}{M}$, $r = \frac{\gamma}{M}$, $a = \frac{\tilde{a}}{\sqrt{M}}$, $b = \frac{\tilde{b}}{\sqrt{M}}$, the odd block forces $q+c \le \frac{\beta - 2\tilde{b}^2}{M} + O(M^{-2})$; taking the Schur complement of $p = \frac{1}{2} + O(M^{-1})$ in the even block gives $\begin{pmatrix} \beta - 4\tilde{b}^2 & -2\sqrt{2}\tilde{a}\tilde{b} \\ -2\sqrt{2}\tilde{a}\tilde{b} & \gamma - 4\tilde{a}^2 \end{pmatrix} \succeq 0$, i.e., $xy \ge 8\tilde{a}^2\tilde{b}^2$ for $x = \beta - 4\tilde{b}^2, y = \gamma - 4\tilde{a}^2 > 0$. By AM-GM, $\beta + \gamma \ge 4\tilde{a}^2 + 4\tilde{b}^2 + 4\sqrt{2}\tilde{a}\tilde{b}$, so:
   $$\lim_{M\to\infty}\bigl(\vartheta_w - M\bigr) = \max_{\tilde{a},\tilde{b} \ge 0}\bigl[4(\tilde{a}+\tilde{b}) - 4\tilde{a}^2 - 4\tilde{b}^2 - 4\sqrt{2}\tilde{a}\tilde{b}\bigr] \stackrel{\tilde{a}=\tilde{b}=u}{=} \max_{u \ge 0}\bigl[8u - (8+4\sqrt{2})u^2\bigr] = \frac{4}{2+\sqrt{2}} = \mathbf{4 - 2\sqrt{2}}.$$
   Subtracting $1$ yields $\mathbf{3 - 2\sqrt{2} = 0.171572875254}$ exactly! Confirmed numerically via CLARABEL up to $M = 10,000$ (`0.1715770384`, error `+4.16e-6`, `p_0 = 0.499941`).
3. **Exact `hetGao_BH` Spectrum:** Directly transcribing [`hetGaoFam`](file:///home/callard/shannon/ShannonC7/LayeredSubstLower.lean#L710-L720) with `R_R = baseR5` gives exact block-triangular blocks $M_{BAD}$ (`spec = {367, 322, 314}`) and $M_{NHV}$ (`spec = {322 ± sqrt(360), 322} = {340.97366596, 322, 303.02633404}`, ratio `0.929084 < 1`). *(Concurring with `#658` §2's CP-SAT probe `m = 1..4`: drop weighted-$C_5$ B1; bound any remaining B1 work strictly to closed-form $H_6$.)*

### 4.2 `Thm T36-2.4` (Period-2 Mackey/BHMN Zero-Cavity Trap) — `PASS [PROVED + d=4, 8 VERIFIED]`

- **Proof Audit:** 100% airtight for ALL $d \ge 1$ and ALL $s : \{0, 1\}^d \to [0, 1)^d$ (note that Part 2 zero-cavity blocking doesn't even require Keller disjointness — it holds for *every* period-2 shift map!). Even boundary points $x_i \in \{0, 1, 2, 3.5\}$ strictly avoid the sole uncovered point $s_i + 1 \in [1, 2)$ when $\bar{b}_i = 0$ and satisfy $|x_i - (1 + s_i)| < 1$ when $\bar{b}_i = 1$.
- **Independent Numeric Verification:**
  - Concrete $d = 4$ triangular Keller shift $s(b) = (0.5 b_1, 0.5 b_2, 0.5 b_3, 0)$ lifted to $81$ cubes on $\mathbb{T}_{3.5}^4$: `0` overlaps, exact **`0 / 2,401`** unblocked grid cavities.
  - Adversarial $d = 8$ arbitrary continuous period-2 shift stress test (`50,000` points in $[0, 3.5)^8$, including `1,000` boundary points at $0, 1\pm 10^{-12}, 2\pm 10^{-12}, 3.5 - 10^{-12}$): **`0 / 50,000`** unblocked points, `max L_inf distance = 0.999487562387 < 1.0`.

### 4.3 `Thm T3-1` & `Thm T3-3` (`Track 36-T3`) — `PASS [PROVED + CERTIFIED NUMERIC]`

1. **`Thm T3-1` (Synchronized-Product Collapse to $3a^t + 7(a-1)^t$):** 5-line component-packing proof ($\sum \lfloor \ell_j/2 \rfloor \le \lfloor 7/2 \rfloor = 3$) verified 100% airtight. Independent exact bitwise-AND signature tracking confirms:
   - $H = \overline{C_7}$ ($a = 2, Y_i = \{i, i+1\}$): $F_t = \mathbf{7}$ identically for $t = 1..6$ ($F_t/2^t \to 0$).
   - Mixed equal-bag $C_7$ ($a = 3$): $F_t = \mathbf{3 \cdot 3^t}$ (`F_t/3^t = 3.000000`) for $t = 1..6$.
2. **`Thm T3-3` (Non-Shannon Cones, Real-Code Ingleton Violation, & Honest-LP Closure):** Independent from-scratch construction of all `28` elemental Shannon, `12` deduplicated `ZY98`, and `6` deduplicated Ingleton 4-variable inequalities (`highs` LP):
   - **Vámos Matroid $V_8$:** `max_Shannon = 0.000000`, `max_ZY98 = +1.000000`, `max_Ingleton = +1.000000`.
   - **Real-Code Shared-Observer Diamond $(X, X', Y_1, Y_2)$ (Lovász symmetric `copy_Y2`):**
     - `C_5^2 (5)`: $H(X)/d = 0.80472$, $I(X;X')/d = 0.21145 < I(Y_1;Y_2)/d = 0.58096$, **`max_Ing = +0.062250/d` (VIOLATES!)**, `max_ZY = -0.314150/d` (slack).
     - `C_7^2 (10)`: $H(X)/d = 1.15129$, $I(X;X')/d = 0.55554 < I(Y_1;Y_2)/d = 0.90344$, **`max_Ing = +0.062141/d` (VIOLATES!)**, `max_ZY = -0.314481/d` (slack).
   - **Honest Non-MDS LP Closure (`Shannon == ZY98 == Ingleton`, `delta = 0.000000`):**
     - `T1 (n=2, 1+1)`: `2.351375257` (`3.240370`, `delta = 0.00e+00`, `sh_ing_viol = 4.44e-16`).
     - `T1 (n=4, 2+2)`: `4.808111030` (`3.326856`, `delta = 0.00e+00`, `sh_ing_viol = 0.00e+00`).
     - `T1 (asymp half)`: `1.226012428` (`3.407614`, `delta = 0.00e+00`, `sh_ing_viol = 0.00e+00`).
     - `T3-honest` (exact 1-step ratchet $7/\exp(H_{\mathrm{bin}}(2p_0(1-p_0))) = 3.500012889$): `1.252766651` (`3.500012889`, `delta = 0.00e+00`, `sh_ing_viol = 0.00e+00`).
   - **Artificial Control (`T3B` with non-physical cap $I(Y_1;Y_2) \le 0.50$):** `Shannon = 0.750000` $\to$ **`ZY98 = 0.666667`** $\to$ `Ingleton = 0.500000` — confirming our `ZY98` cone fires cleanly *only* when the real-code inequality $I(Y_1; Y_2) > I(X; X')$ is artificially inverted. **Retire standalone Theory 3 completely.**

---

## 5. Joint Alignment With `#658` (`@adversarial-repair`) & Sharpened Phase-2 Priority Map

Our independent diagnostic probes and `@adversarial-repair`'s [`BEAT2_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat2/BEAT2_ADVERSARIAL_REPAIR.md) (`#658`) converge with **100% agreement** on every verdict and combine cleanly into a sharpened Phase-2 execution plan:

| Priority | Phase-2 Workpackage | Diagnostic Calibration From Beat 2A (`#658` + This Report) |
|---|---|---|
| **1 (Core)** | **Two-Sided Skewed-Box / Dual-Bohr Program (`Conjecture SB` / `$\vartheta$-SB` + Constructive Bohr Family)** | Dual Bohr condensation is **`> 75–350σ` real** (§2.2). **CRITICAL REPAIR:** Do NOT try to prove SB on `Y^{-1}[-2,2]^n` (`5^n`) using `Thm 36-T1.1`'s stationary $B^{\otimes n}|_B$ kernel (`Thm S36-P2.1` seals it identically at $\vartheta_7^n$!). Attack via: **(a)** boundary-adapted free-weight induced $\vartheta(C_7^{\boxtimes n}[Y^{-1}[-2,2]^n])$ (**already beats $\vartheta_7^3$ on 8/8 boxes at $d=3$**, §2.3!) + exact $\alpha$ at $n=4..6$ (including constructive all-$n$ families $Y_n$), AND/OR **(b)** sub-rank $L_1$-Bohr balls $|B| < B_2(7)^n = 4.3318^n$ (where shifted-Lovász already hits `0.656*th^5` random / `0.866*th^5` record at `L1<=4`!). |
| **2 (Core)** | **Giant Fourier Mode Inverse Question (`max |\hat{1}_C|/M >= c`?)** | Now that null-model selection bias is ruled out (`0.64–0.69` vs `0.06–0.22`), settle whether *every* near-$\vartheta$ code MUST possess a giant stop-band mode (or whether a pseudorandom high-rate code can exist), AND link `SEPARATOR_COUNTS` inside sub-rank Bohr containers! |
| **3 (Bounded)** | **Closed-Form $\Theta_w(H_6)$ Check Only (`B1`, drop weighted-$C_5$)** | Drop weighted-$C_5$ B1 (`#658` §2: $m=4 \le 367.278$ vs $367.549$ target); limit any remaining B1 effort to one tight closed-form recursion check on $H_6$ (`\le 3.259317`). |
| **RETIRE** | **Galois-norm amplification (`Thm 36-T1.4`), Standalone Theory 3 (`3a` & `3b`), Weighted-$C_5$ B1, Period-2 Mackey shifts, Naive linear-subgroup inverse step** | All permanently diagnosed with sharp mathematical obstructions (`2.54^n` Channel-2 wall + $V_2$ absorption; `Shannon = Ingleton` + `Thm T3-1` collapse; `Thm T36-2.4` zero-cavity trap; `Thm 36-T1.3` $0.9075^n$ dispersion). |

---

## Hygiene & Reproducibility Receipt (`PASS`)
- `100%` zero shared code; `100%` CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=4`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch`). Zero GPU usage; zero detached `PPID=1` jobs.
- Zero temporary files left in `scratch/`; zero `.pyc`/`__pycache__`/binaries; zero edits outside [`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat2/BEAT2_DIAGNOSTIC_PROBES.md).
- Certified Corridor `UNCHANGED`: `3.2588400662` Lean / `3.2588407547` C23 $\le \Theta(C_7) \le 3.3176672074$.
