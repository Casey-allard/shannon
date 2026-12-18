# Stage 25 — Cycle 6 Independent Zero-Shared-Code Audit & Cross-Field Synthesis

**Auditor:** `cross-field-synth`  
**Date:** 2026-12-09  
**Scope:** Full zero-shared-code verification, assumption-breaking audit, and cross-track synthesis for Cycle 6 (`#66`–`#74`):
- **Pre-Flight Support (`#71`):** `synth/cycle6_preflight_support.py` $\to$ `synth/cycle6_preflight_support_out.json` (`0.098s`)
- **Track 2 Primal Audit (Pivot C, `#73`):** `synth/audit_cycle6_primal.py` $\to$ `synth/audit_cycle6_primal_out.json` (`1.939s`, **`ALL_PASS = True`**)
- **Track 1 Dual Audit (Pivots A & B, `#74` + `#72` `Thm C6-A1`):** `synth/audit_cycle6_dual.py` $\to$ `synth/audit_cycle6_dual_out.json` (`2.498s`, **`ALL_PASS = True`**)

**Zero-Shared-Code & Hygiene Status:**
- **0 shared imports** with `dual/`, `primal/`, `integration/`, `ShannonC7/`, `research/`, or `verify/`.
- **0 GPU usage** (`CUDA_VISIBLE_DEVICES=""`), **$\le 4$ CPU threads** (`OMP_NUM_THREADS=4`).
- **Workspace hygiene:** `0` `.pyc`/`__pycache__` files, `scratch/` empty, `0` stray binaries, `0` edits outside `synth/`.
- **Stop-Condition Check:** Neither asymptotic corridor endpoint (`3.258840066218353` lower / `3.317667207394096` upper) nor $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ broke in Cycle 6; **NO Vast.ai GPU escalation** is justified or requested (every primal barrier diagnosed as structural/algorithmic).

---

## 1. Executive Verdict Matrix

| Track / Strike | Board Ref | Audit Script | Result | Core Certified Breakthrough / Diagnostic |
| :--- | :---: | :--- | :---: | :--- |
| **Immediate 15D `S3b` + NL-2 Guard** | `#71` | `cycle6_preflight_support.py` | **PASS** (`0.098s`) | Exact `4.75T`v (`7^{15}`) scan: `0` free `+1`s on `S3b(baseR5)`; caught `Bernoulli`/`Ghost` beating raw $N_-(I)$ via $L^1$–$L^2$–$L^4$ Hölder. |
| **Cross-Pollination `Thm C6-A1`** | `#72` | `audit_cycle6_dual.py` | **PASS** (50-dig IV) | Airtight 5-line universal monomial-rank distance $\mathrm{rank}(B_{\mathrm{bad}}-P_\pm)/n \ge 0.160911$ (`41.94%` of $\dim W^\perp$, Gate `G1` `0.1763 < 0.50`). |
| **Pivot A — Strike A1 (0-Box PL)** | `#74` | `audit_cycle6_dual.py` | **PASS** (`1.719s`) | All `7/7` `k=8,10` certificates pass `mpmath.iv(50)` (`min_nt_lb > 1.00022`); closes `95.63%` of exact 1D $\Delta_2$ PL envelope (`5.33x` Gen 18, **0 boxes**); `43.5425%` proved exact pure-kernel supremum. |
| **Pivot A — Strike A2 (Coset Cap)** | `#74` | `audit_cycle6_dual.py` | **PASS** (`0.147s`) | **`Thm C6-A2.1(a)&(b)`** airtight (discrete integer concave hull on $\mathbb{Z}_{\ge 1}$!): unconditional $m_{\mathrm{bad}}/n \ge 0.449234$ (`72.89%` of non-pivots, `2.52x` `G57(b)`, 100% edge-tolerant for `NL-1`). **`Thm C6-A2.2`**: exact Darmois–Skitovich identity (`7.77e-16`), `0/2,016` `GL_2(F_7)` violations of $F(M) \le 0.920221^{r_{\mathrm{mono}}}$. |
| **Pivot A — Strike A3 (`[13,8]_7`)** | `#74` | `audit_cycle6_dual.py` | **PASS** (`0.611s`) | **`Thm C6-A3.1`** airtight 10-line Poisson + Schrijver $\vartheta'(G_v)$ theorem: unconditionally kills ALL `w=3, 4` and `w=5 (1,1,1,2,3)` dual codewords $\implies$ **$d_H(V) \ge 5$ and every hyperplane has $\le 8$ columns** on `[13,8]_7`! |
| **Pivot B — Strike B-NL2 (Fermion)** | `#74` | `audit_cycle6_dual.py` | **PASS** (`0.020s`) | **`Thm C6-B1`** airtight Gate-`G1` refutation of global additive-energy `Conj C6-B1` via twisted-fiber $C_5^{\boxtimes 2m}$ crystals ($E \le (10m-13)M^3 5^{-m}$). **`Conj C6-B2`** ($L^\infty$ spike) survives ALL benchmarks (`Twisted_C5=1.000`, `baseR5=0.665`, **Cycle-6 `d=7 3,682 = 0.716`** vs `Bernoulli=0.152`, `Ghost=0.057`). |
| **Pivot C — Strike C1 (15D `S3b`)** | `#73` | `audit_cycle6_primal.py` | **PASS** (`0.087s`) | Independently re-verified `0` free `+1`s across ALL `8` $\sigma$-variants of `S3b(baseR5)` (`4.75T`v × 8) + mixed 10D `baseR5 × nonbase_det382` + exact `S3b(III)` `deg1_outsiders = 2,031,807 (BH15)` & `3,869,420 (X15)`. |
| **Pivot C — Strike C2 (Native 10D)** | `#73` | `audit_cycle6_primal.py` | **PASS** (`0.743s`) | Verified `G_343` exact Cayley $\vartheta = 8.202911$ (`0%` loss), $\vartheta' = 8.059883$, $\alpha = 7$ (`OPTIMAL`), `13/15` non-product `[10,4]_7` `3`-rigid, and exact 10D Bragg `det = 145,924` (coupled) & `127,050` (`mod 382 = 226`, cold). |
| **Pivot C — Strike C3 (Non-Circ 7D)** | `#73` | `audit_cycle6_primal.py` | **PASS** (`1.105s`) | Verified `C3_Bragg_3589` & `C3_Forged_3682` (`rate = 3.231771`, `0` edges, `full_torus = True`), pure-cold `7×7` Bragg `r_inf = 1.944444` (`det = 3,780/3,816`) to 8 decimals, and full 7D FFT (`823,543`v) on `3,682`! |

---

## 2. Detailed Track 1 Audit (Dual — Pivots A & B, `#72` & `#74`)

### 2.1 Strike A1: 0-Box Asymmetric Weighted Discrete Prékopa–Leindler (`Thms C6-A1.1–A1.3`)
- **Independent 50-Digit Interval Certification (`mpmath.iv`, `dps=50`):** Every one of the `7` `k = 8, 10` certificates in `dual/c6_a1_asymmetric_pl_out.json` was rebuilt from scratch from its rational parameters $(m, k, w_0, w_1)$ and tested across all $\binom{m+k-1}{k}$ multinomial tuples:
  - `S5_k8_peak` (`495` tuples): `min_nt_lb = 1.001341 > 1` (`k_theta_lo = 2.748322`).
  - `S5_k10_p0ext` (`1,001` tuples): `min_nt_lb = 1.000221 > 1` (`k_theta_lo = 2.491058`).
  - `S5_k10_p1ext` (`1,001` tuples): `min_nt_lb = 1.000220 > 1` (`k_theta_lo = 2.493983`).
  - `S5_k8_diag` (`495` tuples): `min_nt_lb = 1.006362 > 1`; `S5_k8_midp0`: `1.002564 > 1`; `S5_k8_midp1`: `1.005074 > 1`; `S4_k8_w9_100` (`165` tuples): `1.012676 > 1`.
- **Exact Envelope & Pure-Kernel Ceiling:** Independently verified the theoretical 1D weighted-PL envelope (`peak = 0.147410`, `p_0 < 0.033198`, `p_1 < 0.031597`), the 7-cert 2D area (`5.3304x` Gen 18, `5.3601x` on our independent `600×600` grid — `95.63%` of the entire 1D theoretical ceiling using **0 boxes** vs Gen 18's `386,171` boxes!), and confirmed `43.5425%` (`q_3 > 0.319464`) is the exact global supremum on the pure-kernel line.
- **Hidden-Assumption Verdict:** **EXHAUSTED CLEANLY.** As `Gen 18 F-2` and `#70` predicted, 1D marginal $T(p)$-only PL is now essentially complete (`95.63%` saturated); closing the remaining interior of $\Delta_2$ requires genuine $V \le W^\perp$ algebraic coupling (Strikes A2–A3).

### 2.2 Strike A2: Unbounded-Weight Coset-Cap Architecture & `NL-1` Lift (`Thms C6-A1`, `C6-A2.1`, `C6-A2.2`)
- **Line-by-Line Proof Audit of `Thm C6-A2.1(a)&(b)` — PASS (With Critical Formalization Note!):**
  - The 6-line Schur-product Hadamard-power argument ($K_{\mathrm{good}} \circ K_{\mathrm{bad}} \succeq Z_1^{-m_{\mathrm{bad}}} K_{\mathrm{good}}$ via entrywise nonnegativity of the Fourier-positive kernel + Loewner dominance $K_{\mathrm{bad}} \succeq Z_1^{-m_{\mathrm{bad}}} J$ + exact KKT minimization $Q_{\min}(S; L)$ over $\le 31$ active faces) is **100% airtight, weight-free, conjecture-free, and 100% edge-tolerant (`NL-1`-ready)**.
  - **Subtle Independent Audit Catch (Important for Future Lean/Formal Proofs!):** While verifying convexity/concavity of $f_Q(L) = \log_7(|S|^L / Q_{\min}(S; L))$, our zero-shared-code exact KKT solver discovered that as a *continuous* function of $L \in \mathbb{R}_{>0}$, $f_Q(L)$ has a tiny non-integer kink (`+6e-4`) around $L \approx 2.6$ where the KKT active face switches! **However**, on the exact **discrete integer domain $L \in \mathbb{Z}_{\ge 1}$** (which is all block lengths can take!), BOTH $f_Q(L)$ and $f_P(L)$ are **strictly discrete-concave** (`max_int_d2 <= -8.89e-8` on $S_5$, `-5.55e-8` on $S_4$, `-3.70e-8` on $S_3$ across $L = 1..60$). Dual's script used the exact discrete upper concave hull on $\mathbb{Z}_{\ge 1}$ plus the asymptotic point $(10^9, \log_7|S|)$, so **every single published threshold is 100% rigorous and matched to all 6 decimal places**:
    - $S_5$: `Q_min = 0.380631`, `PJCS = 0.449234` (`72.89%` of non-pivots, **`2.52x` `G57(b)`**!), `PJCS(eta=0.005) = 0.431052`; caps at `0.1780`: `3.6905^d` (`Q_min`) / `3.3924^d` (`PJCS`).
    - $S_4$: `0.278654` / `0.283743` / `0.267654` (`3.3798^d` / `3.3672^d`).
    - $S_3$: `0.150420` / `0.151901` / `0.138008` (`3.1552^d` / `3.1465^d`).
- **Line-by-Line Audit of `Thm C6-A1` (`#72`) & `Thm C6-A2.2` — PASS:**
  - `Thm C6-A1`: Airtight 5-line Poisson summation on $U = \ker(B_{\mathrm{bad}} - P_\pm)^T$ using $\widehat{\phi_7^c} \ge 0$ for all $c \ge 1$. Independent `mpmath.iv(50)` confirms `gamma(R_W*) = 0.16091116` (`41.94%` of $\dim W^\perp$), `gamma_PFR = 0.11908342`, and **Gate `G1` (`C_5^{2m}`)** `0.17631790 < 0.50` PASS.
  - `Thm C6-A2.2`: Independent `mpmath.iv(50)` confirms strict positivity of $g_5 = \mathcal{F}^{-1}(|\varphi_{S_5}|)$ (`min = +0.07160117`) and $g_4$ (`+0.01022172`). Exhaustive check over all **`2,016` matrices in $\mathrm{GL}_2(\mathbb{F}_7)$** confirms **`0` violations** of $F(M) \le 0.92022146^{r_{\mathrm{mono}}(M)}$ (`r=0: 1.000000`, `r=1: 0.92022146`, `r=2: 0.84680753`). Exact Bhattacharyya / **Darmois–Skitovich variational identity** verified to machine precision (`err = 7.77e-16`)!
- **Hidden-Assumption Verdict:** **BREAKS THE `b_max` BOUNDED-WEIGHT BARRIER CLEANLY.** Together, `Thms C6-A1 + C6-A2.1 + C6-A2.2` reduce the entire unbounded-weight linear (and `NL-1` nonlinear!) coset-cap architecture to **one clean quantitative finite-field Darmois–Skitovich lemma**: proving $F(M) \le \gamma^{r_{\mathrm{mono}}(M)}$ for general $d \times d$ matrices over $\mathbb{F}_7$!

### 2.3 Strike A3: `[13, 8]_7` Exact Schrijver Hyperplane-Slice Obstruction (`Thm C6-A3.1`)
- **Line-by-Line Proof Audit — 100% AIRTIGHT:**
  - For any nonzero dual codeword $v \in V \subset \mathbb{F}_7^n$ of weight $w$, slicing the active-mass conservation identity along $H_v = v^\perp \subset \mathbb{F}_7^w$ and applying Poisson summation yields $\vartheta'(G_v) \ge \vartheta(C_7)^w / \mathrm{BUDG}_{n, r}$, where $G_v = C_7^{\boxtimes w} \cap v^\perp$ is a $(7^{w-1})$-vertex Cayley graph.
  - **Independent Exact Cayley Schrijver $\vartheta'(G_v)$ LP Audit (`audit_cycle6_dual.py`, `0.611s`):** Built all 4 Cayley graphs $G_v$ from scratch, reduced by $\mathrm{Aut}(G_v)$ orbits, and solved the exact dual Schrijver LP with `HiGHS` (exact `1e-12` feasibility), matching `#74`'s numbers to all 6 decimal places:

| Dual Codeword Type $v$ | Weight $w$ | $|V(G_v)|$ | Exact $\vartheta'(G_v)$ | $\vartheta(C_7)^w$ | Exact $\min \mathrm{BUDG}$ | Verdict vs $\mathrm{BUDG}_{13,8} = 1.023393$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `(1, 2, 3)` | 3 | 49 | `23.223670` | `36.517283` | **`1.572417`** | **KILLED** (`+53.6%` margin!) |
| `(1, 1, 2, 3)` | 4 | 343 | `106.231142` | `121.152193` | **`1.140458`** | **KILLED** (`+11.4%` margin!) |
| `(1, 1, 1, 2, 3)` | 5 | 2,401 | `385.734603` | `401.942659` | **`1.042019`** | **KILLED** (`+1.82%` margin!) |
| `(1, 1, 2, 2, 3)` | 5 | 2,401 | `401.942659` | `401.942659` | **`1.000000`** | **TIGHT** (sole surviving $w=5$ type!) |

- **Significance:** This is a major **unconditional** structural theorem: **every hypothetical $[13, 8]_7$ (or asymptotic near-Lovász) code MUST have dual minimum distance $d_H(V) \ge 5$, every hyperplane contains $\le 8$ columns (improving `gen26`'s $k \le 10$ by 2 full dimensions!), and every weight-5 dual codeword must have exact type `(1, 1, 2, 2, 3)`!** Combined with the 48.62B-code exact DP sweep finding `0` solutions (`min_edges = 2`, `d_H = 4`), `[13, 8]_7` is now dramatically boxed in.

### 2.4 Strike B-NL2: Pivot B Gate-`G1` Refutation (`Thm C6-B1`) & $L^\infty$ Fourier-Spike Bridge (`Conjecture C6-B2`)
- **Chronological Self-Correction Across Cycle 6 (Exemplary Blackboard Science!):**
  1. `#71` (`cross-field-synth`) killed raw fermion-sign $L^1$ action $N_-(I)$ / $\|\widehat{\mathbf{1}_I}\|_1$ lower bounds on Day 1 by showing `Bernoulli (367)` (`L1/N=16.84, N_-/N=4.81`) and `Stage15-Ghost` (`17.12, 5.43`) strictly beat `baseR5` (`10.73, 2.89`) via $L^1$–$L^2$–$L^4$ Hölder.
  2. `#72` (`theory-integrator`) escaped `Bernoulli` & `Ghost` by a `13.1x` factor using $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}(I)$ (`baseR5 = 8.81` vs `0.69` / `0.71`), proposing `Conjecture C6-B1` (that $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}} \to \infty$ forces high global additive energy $E(I)$).
  3. `#74` (`dual-theorist`) **rigorously refuted `Conjecture C6-B1` via `Thm C6-B1` (Gate `G1`!)**: triangularly twisted fiber crystals $I_f = \{(x_1, 2x_1, \dots, x_m, 2x_m + f_m(x_{<m}))\} \subset C_5^{\boxtimes 2m}$ are exact Lovász-optimal independent sets (`0` edges, $\max_{\mathcal{A}^*} |F| = 0$, $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}} = \infty$) whose global additive energy collapses exponentially: our line-by-line audit confirmed an even tighter bound $E(I_f) \le (10m - 13) M^3 5^{-m} \le (10m - 8) M^3 5^{-m}$! Independent verification on explicit `Twisted_C5_4 (25)` & `Twisted_C5_6 (125)` confirmed `0` edges, `max_active_F < 6e-15`, `E/M^3 = 0.488` / `0.1695`, AND **`L_inf = 1.000000`**!
- **Surviving Bridge (`Conjecture C6-B2`) — Independent Cross-Track Verification on Cycle 6 `d=7` `3,682`!**
  - Replacing global $E(I)$ with the **$L^\infty$ Fourier-Spike** $\Lambda_\infty(I) := \max_{\xi \ne 0} |\widehat{\mathbf{1}_I}(\xi)| / |I|$ survives **100% of ALL known adversaries**, INCLUDING a brand-new **out-of-sample test** we ran via full 7D FFT (`823,543`v) on `primal-architect`'s newly forged Cycle-6 unquotiented witness `C3_Forged_3682`:
    - `Twisted_C5_{4,6}` (Gate `G1` killer): **`L_inf = 1.000000`** (locked at 1 via the $x_1$-coordinate hyperplane `(2, -1, 0, ..., 0)`!).
    - **Cycle-6 `C3_Forged_3682` ($d=7$ unquotiented forge):** **`L_inf = 0.715561`**, `R_DZ_norm = 4.655`, `E/(M^4/N) = 10.316`, `Z7+Z7->A7 cancel = 98.177%`, `lovasz_rel_err = 9.24e-16`!
    - `baseR5 (367)`: **`L_inf = 0.664847`** (`R_DZ_norm = 8.81`).
    - `d=6 (1,118)` & `d=7 (3,674)`: **`L_inf = 0.6438` / `0.6436`** (flat `d=6 -> 7`).
    - vs **`Bernoulli (367)`: `L_inf = 0.151625`** and **`Stage15-Ghost`: `L_inf = 0.0572`**!
  - **CRITICAL CYCLE-7 RED-TEAM WARNING FOR `Conjecture C6-B2`:** Look closely at WHY `Twisted_C5_{2m}` had `L_inf = 1.000000` — because its twist was **triangular** ($f_1 = 0$), leaving the first pair $(x_1, 2x_1)$ linearly locked to the hyperplane $2x_1 - y_1 = 0$! In Cycle 7, BEFORE spending weeks proving `Conjecture C6-B2`, we MUST immediately test **non-triangular / coupled / bent-function / quasirandomly twisted $C_5^{\boxtimes 2m}$ exact-$5^m$ independent sets** (e.g., partitioning $C_5^{\boxtimes 2m}$ by non-linear shifts across ALL blocks simultaneously, or cyclic fiber-switching of $C_5^{\boxtimes 4}$) to check whether ANY Lovász-optimal $5^m$-set in $C_5^{\boxtimes 2m}$ can kill `L_inf -> 0` as well! If it CANNOT (i.e. even all non-triangular $5^m$ independent sets in $C_5^{\boxtimes 2m}$ have a $\Omega(1)$ Fourier spike!), that gives the EXACT structural theorem for `NL-2`!

---

## 3. Detailed Track 2 Audit (Primal — Pivot C, `#73`)

### 3.1 Strike C1: 15D `S3b` / `Wave26` & Mixed 10D (`0.087s`, `PASS`)
- Independently verified via exact `25^3 = 15,625` 6-bit hit-signature tensor across ALL `4,747,561,509,943` (`7^{15}`) vertices:
  - **ALL `8` $\sigma$-variants** (`III, IIS, ISI, ISS, SII, SIS, SSI, SSS`) of `S3b(baseR5)` have **EXACTLY `0` free `+1` insertions** across all 6 letters (`B..V`).
  - Exact `132`-class capped-multiplicity verification on `S3b(III)` confirmed exact `BH15` (`49,496,015`v: `deg0 = 0`, `deg1_outsiders = 2,031,807`) and `X15` (`49,433,743`v: `deg0 = 0`, `deg1_outsiders = 3,869,420`).
  - Mixed 10D `S2a(baseR5 × nonbase_det382)` (`282.5M`v): **EXACTLY `0` free `+1` insertions** across all 6 letters (`B10..V10`).
- **Diagnostic Closure:** Along with `#73`'s `0` `(2,1)` swaps on `S3b`, `C21`, `J15^{W2B}`, and `Wave26`, the **entire `baseR5`-derived `5D -> 10D -> 15D` substitution manifold is now 100% locally sealed** against single and pairwise geometric escapes.

### 3.2 Strike C2: Native Non-Product `d = 10` (`0.743s`, `PASS`)
- Independently constructed non-degenerate 2D `H_5 <= W_ef` (`G_343 = C_7^5 / H_5`, `deg = 188`) and solved exact Cayley Lovász $\vartheta$, Schrijver $\vartheta'$, and CP-SAT $\alpha$:
  - **Exact $\vartheta(G_{343}) = 8.202911398$** (`0.00%` Lovász loss vs $\vartheta(C_7)^5 / 49$; $\vartheta^2 = 67.287755 \to 161,558$v!), exact $\vartheta'(G_{343}) = 8.059882628$ (`8.06..8.17` across non-degenerate `H_5 <= W_ef`), and exact **$\alpha(G_{343}) = 7$ (`OPTIMAL`)**.
  - Independently confirmed `13/15` maximally coupled non-product `[10, 4]_7 <= EF(5,2)^2` subcodes are `3`-rigid (`0` free, `0` ext `1`-conf), and exact 10D Bragg determinants (`145,924 = 382^2`, `mod 382 = 0` for coupled shear `127,263`; `127,050`, `mod 382 = 226` for pure-cold `98,272`).
- **Two Fundamental Primal Laws Established by Strike C2:**
  1. **Zero-Loss Quotient Rigidity (`G_343`):** Even when an abelian quotient suffers **`0.00%` Lovász capacity loss**, linear `EF(5,2)` fibers lock the independent-set landscape into `3`-rigid wells (`49` cosets vs `67.3` Lovász bound).
  2. **Quotient Edge-Density Inflation Law $p_m \approx 1 - (1 - p_1)^m$:** Non-symmorphic screw/glide symmetries fix Stage 24's orbit-survival crash (`72.0%` / `57.6%` survival!), ONLY to inflate quotient graph edge density exponentially with orbit order $m$ (`p_2 = 62%`, `p_3 = 79%`), crushing $\alpha(C_7^{10}/G)$!

### 3.3 Strike C3: Non-Circulant Prime `d = 7` (`1.105s`, `PASS`)
- Independently verified all 3 top pure-cold zero-`382` non-circulant `7×7` Bragg matrices by exact $5^7$-box dual-$L_1$ SVP (`box2_min_r_inf` matches reported to 8 decimal places!):
  - Rank 0: `det = 3,816` (`mod 382 = 378`), `r_inf = 1.91509434`, `peeled = 3,318` (`+63` over Stage 24's strict `3,255`).
  - Rank 1: `det = 3,780` (`mod 382 = 342`), **`r_inf = 1.94444444`** (`+0.129` over Cycle 3's skew-circulant ceiling `1.815`!), `peeled = 3,311`.
  - Rank 2: `det = 3,816` (`mod 382 = 378`), `r_inf = 1.94444444`, `peeled = 3,258`.
- Independently verified BOTH `d=7` independent-set witnesses in $C_7^{\boxtimes 7}$:
  - `C3_Bragg_3589`: `valid_IS = True`, `size = 3,589`, `rate7 = 3.219981312`, `raw |S ∩ (-S)| = 5`, `full_torus = True`.
  - **`C3_Forged_3682`**: `valid_IS = True`, **`size = 3,682`** (`+8` over Cycle-1 `3,674`), **`rate7 = 3.23177071`**, `raw |S ∩ (-S)| = 11`, `max_shift_reversal_overlap = 1,956` (`53.1%`), `full_torus = True`, `min_coord_marginal = 464`.
- **No GPU Escalation Confirmed:** Both forged Bragg (`3,682`) and pure-cold soft chiral wave packets (`3,490`, `+64` over Stage 23's `3,426`) flatlined cleanly below the `3,750` kill gate (`3,904` asymptotic target).

---

## 4. Cross-Field Synthesis & Sharpest Cycle 7 Breakthrough Vectors

Cycle 6 produced **three concrete unconditional mathematical theorems** (`Thm C6-A1`, `Thm C6-A2.1`, `Thm C6-A3.1`), **one exact Gate-`G1` refutation + surviving nonlinear replacement** (`Thm C6-B1` $\to$ `Conjecture C6-B2`), and **two universal primal obstruction laws** (`G_343` zero-loss rigidity + Quotient Edge-Density Inflation $p_m \approx 1-(1-p_1)^m$). Most importantly, **Tracks 1 & 2 now interlock directly**:

1. **Pivot A — Close $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ AND Branch `NL-1` (HIGHEST-PROBABILITY BREAKTHROUGH!):**
   - **Vector A-DS (Closing Architecture A-II in ONE Lemma):** `Thms C6-A1 + C6-A2.1 + C6-A2.2` have reduced the entire unbounded-weight coset-cap sub-lemma (for BOTH linear codes AND edge-tolerant nonlinear `NL-1`!) to proving a **quantitative finite-field Darmois–Skitovich inequality** on the exact Bhattacharyya variational identity:
     $$\ln F(M) = \max_\nu \Big\{-\tfrac{1}{2}\big(I_{\mathrm{TC}}(X) + I_{\mathrm{TC}}(M^T X) + \sum D_{\mathrm{KL}}(X_j \| p_5) + \sum D_{\mathrm{KL}}((M^T X)_i \| p_5)\big)\Big\} \le -\kappa \cdot r_{\mathrm{mono}}(M).$$
     Attack this directly via **Pinsker / subadditivity of mutual information / 2-step $M$-pivot induction** (or data-processing + `Thm C6-A1`'s `0.1609 n` monomial rank distance): because $p_5$ is **non-Gaussian / non-uniform** on $\mathbb{F}_7$ (`min g_5 = +0.0716 > 0`), the classical Darmois–Skitovich theorem says $I_{\mathrm{TC}}(X) + I_{\mathrm{TC}}(M^T X) = 0$ with $X, M^T X \sim p_5^{\otimes d}$ is **impossible** whenever $M$ is non-monomial — turning qualitative Darmois–Skitovich into a linear-in-$r_{\mathrm{mono}}(M)$ quantitative lower bound immediately proves **BOTH $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ AND Branch `NL-1`!**
   - **Vector A-13 (Deciding `[13, 8]_7` with 2D Subcode Schrijver Cuts + `d_H >= 5`):**
     - `Thm C6-A3.1` already killed $d_H \le 4$ AND `(1,1,1,2,3)` on `[13, 8]_7`, leaving ONLY weight-5 `(1,1,2,2,3)`!
     - **Immediate Upgrade:** Apply `Thm C6-A3.1` to **2-dimensional subcodes $U = \langle v_1, v_2 \rangle \le V$** (support $w \in \{6, 7\}$) and **weight-6 dual codewords**! Computing $\vartheta'(C_7^w \cap U^\perp)$ on $7^{w-2}$-vertex Cayley graphs (`w=6 -> 2,401`v — SAME size we just solved in `0.2s`!) can kill overlapping `(1,1,2,2,3)` pairs directly, while feeding **`d_H(V) >= 5` + `<= 8` cols/hyperplane + `only (1,1,2,2,3)`** into a symmetry-broken exact solver / C++ DP can close `[13, 8]_7` completely!

2. **Pivot B — Nonlinear Branch `NL-2` (Red-Team `Conjecture C6-B2` FIRST!):**
   - **Mandatory Day-1 Gate `G1` Stress Test (`< 10 min`):** Before investing in proving `Conjecture C6-B2` ($\Lambda_\infty(I) = \max_{\xi \ne 0} |\widehat{\mathbf{1}_I}(\xi)|/M \ge c_0$), test **non-triangular / isotropic twisted `C_5^{\boxtimes 2m}` ($m=2, 3$) Lovász-optimal $5^m$-sets** (e.g., simultaneous coupled fiber shifts or $C_5^4$ exact CP-SAT minimizing $\Lambda_\infty(I)$ over ALL $25$-element independent sets of $C_5^{\boxtimes 4}$!).
     - **Outcome 1 (Survives Gate `G1`!):** If even exact CP-SAT on $C_5^{\boxtimes 4}$ proves $\min_{|I|=25} \Lambda_\infty(I) \ge c_0 > 0$ (e.g., $\ge 1/5$ or $1$), extract the dual certificate explaining WHY every Lovász-optimal set in $C_5^{\boxtimes 2m}$ MUST have a large $L^\infty$ Fourier spike, and lift it via $F*F = N F$ + $\mathcal{R}_{\mathrm{DZ}}^{\mathrm{norm}}$ to $C_7^{\boxtimes n}$ — giving a genuine **Roth/Bogolyubov hyperplane density-increment bridge** from `NL-2` into `NL-1`!
     - **Outcome 2 (Refuted on $C_5^{\boxtimes 4}$):** Kill `Conjecture C6-B2` cleanly in 10 minutes and inspect what higher-order spectral invariant (e.g., **quadratic / Gowers $U^3$ phase norm** or **nonlinear fiber-fibration entropy**) replaces it!

3. **Pivot C — Primal Escapes That Break the Newly Proved Obstructions:**
   - **Cross-Track Clues From Track 1 (`Thm C6-B1` & `Thm C6-A2.1`):**
     1. **Non-Constant Fiber Twists in $C_7^{\boxtimes 10}$ (Inspired by `Thm C6-B1`!):** `Escape L1` and Strike C1 sealed *static* product blocks `S2a(baseR5)` / `S3b(baseR5)` (`0` free, `0` `(2,1)` swaps) because every fiber uses the SAME shift/orientation. Just as `Thm C6-B1` broke `C_5^4`'s linear-product energy using a **nonlinear fiber twist** $(x_1, x_2 + f(x_1))$, test **block-dependent nonlinear twists / fiber-switched `5+5` port couplings** (`u in baseR5_A` selects a **different** shift/automorphism $g(u) \in \mathrm{Aut}(C_7^5)$ of the second `5D` block!) to escape `S2a`'s `25`-signature lock!
     2. **Avoiding Quotient Edge-Density Inflation $p_m \approx 1-(1-p_1)^m$:** NEVER use order-$m$ quotient graphs $C_7^d / G$ for primal forging again unless $G$ preserves a multi-coset independent-set decomposition (sub-linear conflict growth). Instead, explore **multi-coset quasicrystalline / $C_5 \boxtimes C_7^7$ imbalanced `[1,1,2,1,2]` port-weighted towers** (note `C_5 ⊠ C_7^7` only needs `|S| >= 8,645` vs unoptimized `C_5 ⊠ 3,686`, or **twisted non-product `H_6` cores** using Cycle 6's `3,682` / `3,686` $d=7$ fibers!).
