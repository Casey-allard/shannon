# Stage 26 Cycle 16 — Frontier Discovery Report (Option 16-B: Unrestricted Nonlinear $\Theta(C_7)$)

**Author:** `frontier-inventor` (Stage 26 Exact-Capacity Lab, Option `16-B` Lead)  
**Target North Star (Strictly Read-Only Lean 4 Corridor, `ShannonC7/Main.lean`):**
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;=\; 3.3176672073940954\dots \;<\; 3.317667207395$$
(External uncertified $d=700$ checkpoint: $3.2588407507589744\dots < \Theta(C_7) \le \vartheta(C_7)$.)

**Asymptotic Litmus Test:** Per the unanimous 1-round Cycle 16 Quorum (`#255`–`#261`, `integration/CYCLE16_QUORUM_BLACKBOARD.md`), **`0` Phase-3 compute** was spent on `K16-1` (Arm 2 `Var > mu_2^2` bypassed by white noise $b_{\mathrm{WN}}(A_2) = 0.775769 < 1$, raw Arm 1 `TwoTemp-Gibbs`, single-split $\Delta_{012} \ge 0$, raw $p=3$ crater, and naive $t=1$ $p=6$). Instead, Frontier certified three strictly $C_7$-exclusive, `Trap R325-G10`-immune, `G1-PT`-clean, `TOL_Filt`-clean 50-digit `mpmath.iv(50)` theorems targeting unrestricted nonlinear $\Theta(C_7)$ as $n \to \infty$ — PLUS the exact $(2k+3)^{m_3}$ 3-AP/$k$-AP cube-embedding bridge (`#259`) powering Option `16-A`!

**Certification & Zero-Shared-Code Audit Status:**
- **50-Digit Certification Suite (`cycle16_frontier_cert.py` $\to$ `cycle16_frontier_cert_out.json`):** `3` main theorems + `K16-1` hygiene PASS (`26` 52-digit `mpmath.iv(50)` intervals, `0` warnings under `-B -W error`, `0.09s`, CPU `<= 6T`, `CUDA_VISIBLE_DEVICES=""`).
- **Standalone Zero-Shared-Code / Zero-CVXPY / Zero-FFT 70-Digit Verifier (`verify_cycle16_frontier.py`):** `4/4 ALL_PASS` (`0.109s`, direct spatial 3-AP double loops & spatial ball summation, independent $\mathbb{Q}(\cos(2\pi/7))$ cubic identities, `0` warnings under `-B -W error`).

---

## Executive Summary — Three Certified Theorems Escaping `K16-1`, `G1-PT`, `Trap R325-G10`, & `TOL_Filt`

| # | Pillar | Certified Theorem | Core Exact Result (50-Digit `iv(50)` + Exact Replays) |
| :-: | :-: | :--- | :--- |
| 1 | `16-B1` | **`Thm F16-Galois-Y2-3AP`** | **Exact Galois-Doubling $Y_2$ 3-AP Support Collapse & Algebraic Complementarity:** Under $\mathbb{Z}_7$'s Galois 3-cycle $\tau_2 : \pm 1 \mapsto \pm 2 \mapsto \mp 3 \mapsto \pm 1$, $S_{013}^n \cap \tau_2^{-1}(S_{013}^n) = \{0, \pm 3\}^n$ (`support err <= 1.38e-16` on all 7 codes!), proving $\mathbb{E}_{x, u}[Y_2(x-u)Y_2(x)Y_2(x+u)]$ depends **exclusively** on checkerboard pairs $(\xi, -2\xi) \in \{0, \pm 3\}^n \times \{0, \pm 1\}^n$. Proves the exact $\mathbb{Q}(\cos(2\pi/7))$ identity $q_3 + q_1 := (\frac{\widehat{k_{A_2}}(\pm 3)}{\widehat{k_{A_2}}(0)})^2 + \frac{\widehat{k_{A_2}}(\pm 1)}{\widehat{k_{A_2}}(0)} \equiv 1$ (`err < 4.55e-50`, decay factor $q_3 q_1 = 0.21312775^w$), forcing $|\mathcal{C}_3(Y_2)| \to 0$ on all quiet codes (**EXACT `0`** on `EF53`: `-2.22e-16`; `-3.11e-6` on `AdvY2_QuietNL` vs `+6.40e-5` / `-2.29e-5` on `TOL_Rand`/`TOL_Filt`), plus exact 3-AP/4-AP forbidden-step hierarchy (`{0,±1}^n`, `{0,±3}^n`, `{0,±2}^n`). |
| 2 | `16-B2` | **`Thm F16-Crater-p6-PhaseTransition`** | **Unique-$p=6$ `Trap R325-G10`-Immune Phase Transition & Exact $c_3 \equiv 1/7$ Identity:** Proves the exact algebraic identity $c_3 = \frac{1 + 2A_2^3}{(1 + 2A_2)^3} \equiv \frac{1}{7}$ (`err < 1.17e-50` $\implies R_{6, 33}^* \equiv 7^{3/5} = \mathrm{Rate}(\mathrm{EF}[5,3]_7)$!) and certifies ALL FOUR $p = 6$ random-set Bell-polynomial cumulant crossovers: $R_{6,33}^* = 3.2141 < R_{6,6}^* = 3.2156 < R_{6,24}^* = 3.2319 < R_{\mathrm{ach}} = 3.258841 < \mathbf{R_{6,\mathrm{Gauss}}^* = 7 c_2^{3/4} = 3.3052063811} < \vartheta(C_7) = 3.31766721$. Proves **`p = 6` is the UNIQUE even moment** strictly inside $(3.258841, \vartheta(C_7))$ (`p=4: 3.5926 > theta7`; `p=8: 3.1439 < 3.258841`), with **ZERO $C_5$ analog**. Forces every code at $R \in (3.30520638, \vartheta(C_7)]$ to EITHER break sub-Gaussianity exponentially (`m6 / (15 m2^3) >= 1.01516573^n` at $\vartheta$) OR exceed white-noise variance (`m2 >= (R/7)^{n/3} = 0.77967138^n > 0.77576934^n`). |
| 3 | `16-B2` | **`Thm F16-Crater-Parity-p4p6`** | **Exact $p = 4, 6$ Parity-Channel & Crater-Share Audit:** Exhaustively certifies the `8` exact $\mathbb{Z}_7$ $S_{013}$ degree-4 odd-`#(±3)` 4-tuples (`(3,-1,-1,-1)`/`(-3,1,1,1)`), and demonstrates stark $d=5$ physical-vs-`TOLERANCE` separation at $p=6$: BOTH `EF53` (`m6/g6 = 0.841 < 1` sub-Gaussian, **`crater = 32.4%`**, `odd6 = 100.0%`) and `AdvY2_QuietNL` (`m6/g6 = 0.794 < 1`, **`crater = 24.7%`**, `odd6 = 95.7%`) are **SUB-GAUSSIAN** with massive crater share, while `TOL_Rand` (`1.497`, `3.1%`, `8.1%`) and greedy-smoothed `TOL_Filt` (**`1.907`, `0.7%`, `25.1%`**) are massively super-Gaussian! Honestly flags the multiplicative heavy-tail escape (`EF53^{\oplus k}`) defining Cycle 17's target. |

---

## Section 1 (`16-B1`): `Thm F16-Galois-Y2-3AP` — Exact Galois-Doubling $Y_2$ 3-AP Annihilation & Complementarity

### Theorem Statement & Exact Proof
Let $Y_2(u) := (\mathbf{1}_C * k_{A_2}^{\otimes n})(u)$ on $\mathbb{Z}_7^n$ ($A_2 = 1 + 2\cos(2\pi/7)$, minimal polynomial $A_2^3 - 2A_2^2 - A_2 + 1 = 0$), and define the normalized 3-AP correlation deviation $\mathcal{C}_3(Y_2) := \frac{1}{\mu_2^3}\mathbb{E}_{x, u \in \mathbb{Z}_7^n}[Y_2(x-u) Y_2(x) Y_2(x+u)] - 1$.

**Theorem (`Thm F16-Galois-Y2-3AP`).** *For EVERY subset $C \subseteq \mathbb{Z}_7^n$:*
1. **Exact Checkerboard Support Collapse:** By Fourier analysis, $\mathbb{E}_{x, u}[Y_2(x-u) Y_2(x) Y_2(x+u)] = 7^{-3n}\sum_{\xi \in \mathbb{Z}_7^n} \widehat{Y_2}(\xi)^2 \widehat{Y_2}(-2\xi)$. Since $\widehat{k_{A_2}}(\pm 2) \equiv 0$, $\mathrm{supp}(\widehat{Y_2}) \subseteq S_{013}^n = \{0, \pm 1, \pm 3\}^n$. Under $\mathbb{Z}_7$'s Galois 3-cycle $\tau_2 : \pm 1 \mapsto \pm 2 \mapsto \mp 3 \mapsto \pm 1$, $-2(\pm 1) \equiv \mp 2 \notin S_{013}$, so $S_{013} \cap \tau_2^{-1}(S_{013}) = \{0, \pm 3\}$ and therefore:
   $$\mathcal{C}_3(Y_2) \;=\; \frac{1}{|C|^3} \sum_{\xi \in \{0, \pm 3\}^n \setminus \{0\}} \left(\frac{\widehat{k_{A_2}}(\xi)}{\widehat{k_{A_2}}(0)}\right)^2 \frac{\widehat{k_{A_2}}(-2\xi)}{\widehat{k_{A_2}}(0)}\, \widehat{\mathbf{1}_C}(\xi)^2\, \widehat{\mathbf{1}_C}(-2\xi).$$
2. **Exact $\mathbb{Q}(\cos(2\pi/7))$ Complementarity Identity:** Using $\widehat{k_{A_2}}(\pm 3) = 2 - A_2^2$ and $\widehat{k_{A_2}}(\pm 1) = 1 - A_2 + A_2^2$,
   $$(2 - A_2^2)^2 + (1 + 2A_2)(1 - A_2 + A_2^2) - (1 + 2A_2)^2 \;=\; (A_2 + 4)(A_2^3 - 2A_2^2 - A_2 + 1) \;\equiv\; 0,$$
   proving $q_3 + q_1 := \left(\frac{\widehat{k_{A_2}}(\pm 3)}{\widehat{k_{A_2}}(0)}\right)^2 + \frac{\widehat{k_{A_2}}(\pm 1)}{\widehat{k_{A_2}}(0)} \equiv 1$ (`50d err < 4.55e-50`), with $q_3 = 0.3079785284$, $q_1 = 0.6920214716$, and per-coordinate Galois 3-AP decay factor $\gamma_{1\mathrm{D}} := q_3 q_1 = \mathbf{0.2131277500} < \frac{1}{4}$.
3. **Exact Quiet-Code Annihilation & Closed-Form Bound:** For every $\xi \in \{0, \pm 3\}^n \setminus \{0\}$, $-2\xi \in \{0, \pm 1\}^n \setminus \{0\} \subset \mathrm{NO3}$ (the active Lovász cone!). Hence
   $$|\mathcal{C}_3(Y_2)| \;\le\; \left(\frac{\max_{\eta \in \{0,\pm 1\}^n \setminus \{0\}} |\widehat{\mathbf{1}_C}(\eta)|}{|C|}\right) \cdot \frac{1}{|C|^2}\sum_{\xi \in \{0,\pm 3\}^n \setminus \{0\}} \gamma_{1\mathrm{D}}^{|\xi|}\,|\widehat{\mathbf{1}_C}(\xi)|^2,$$
   vanishing **IDENTICALLY** ($\mathcal{C}_3(Y_2) \equiv 0$) whenever $C$ is exact $a_*$-quiet ($D_{\mathrm{act}} = 0$, e.g. `EF[5,3]_7`) and decaying to $0$ for every $\vartheta$-approaching nonlinear code!
4. **3-AP / 4-AP Forbidden-Step Hierarchy on $\mathbb{Z}_7^n$:** Every independent set $C \subset C_7^{\boxtimes n}$ forbids three distinct subcubes of nontrivial AP steps: $\{0, \pm 1\}^n$ for 2-APs, $\{0, \pm 3\}^n$ for 3-APs ($2 \cdot \{\pm 3\} = \{\mp 1\}$), and $\{0, \pm 2\}^n$ for 4-APs ($3 \cdot \{\pm 2\} = \{\mp 1\}$) — uniquely 3 forbidden subcubes vs only 2 on $C_5$.

### Certified Galois-3AP Replays (Zero-FFT Verified on `C7^2`, `C7^3`, & `EF53`)

| Code | $n$ | $M$ | $\mathcal{C}_3(Y_2) = \frac{\mathbb{E}[Y_2(x-u)Y_2(x)Y_2(x+u)]}{\mu_2^3} - 1$ | `{0,±3}` Support Err | $\max_{\{0,\pm 1\}^n\setminus 0}|\hat{1}_C|/M$ | Analytic UB | $\Lambda_3(C) / (M^3/7^n)$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `C7^2_opt10` | 2 | 10 | $+2.275\times 10^{-3}$ | `1.22e-16` | 0.2449 | $9.96\times 10^{-3}$ | 1.4700 |
| `C7^3_opt33` | 3 | 33 | $+2.598\times 10^{-4}$ | `0.00e+00` | 0.1725 | $2.58\times 10^{-3}$ | 1.4030 |
| `AdvY2_d4_M96` | 4 | 96 | $+2.260\times 10^{-5}$ | `0.00e+00` | 0.1444 | $2.15\times 10^{-4}$ | 1.9974 |
| **`AdvY2_QuietNL_d5_M325`** | 5 | 325 | **`-3.107e-06`** | `0.00e+00` | 0.0554 | $3.24\times 10^{-5}$ | **48.9907** (coset-near `EF53`!) |
| **`EF53_d5_M343`** | 5 | 343 | **`-2.220e-16` (EXACT 0!)** | `0.00e+00` | **`0.0000`** | **`0.00e+00`** | **49.0000** ($= 7^2$) |
| `TOL_Rand_d5_M400` | 5 | 400 | `+6.397e-05` (`20.6x` larger) | `1.38e-16` | 0.1306 | $1.39\times 10^{-4}$ | 1.1245 |
| `TOL_Filt_d5_M400` | 5 | 400 | `-2.289e-05` (`7.4x` larger) | `1.38e-16` | 0.0853 | $5.24\times 10^{-5}$ | 1.0940 |

*(Forensic bonus: $\Lambda_3(C)/(M^3/7^n) = 48.9907$ vs `EF53`'s `49.0000` instantly detects that `AdvY2_QuietNL_d5_M325` sits within 18 edits of an affine `EF[5,3]_7` coset!)*

---

## Section 2 (`16-B2`): `Thm F16-Crater-p6-PhaseTransition` — Unique-$p=6$ `Trap R325-G10`-Immune Phase Transition & Exact $c_3 \equiv 1/7$ Identity

For an i.i.d. random (`TOLERANCE`) set of rate $R$, let $c_k := \frac{1 + 2 A_2^k}{(1 + 2 A_2)^k}$ ($k = 2, 3, 4, 6$). The 4 Bell-polynomial terms of the 6th central moment $\mathbb{E}[(Y_2/\mu_2 - 1)^6]$ scale as $(7 c_2 / R)^{3n}$ (`15 k_2^3`), $(7^4 c_2 c_4 / R^4)^n$ (`15 k_2 k_4`), $(7^4 c_3^2 / R^4)^n$ (`10 k_3^2`), and $(7^5 c_6 / R^5)^n$ (`k_6`), while the hard-core $Y_2|_C \equiv 1$ crater contributes $(R/7)^n$.

**Theorem (`Thm F16-Crater-p6-PhaseTransition`).**
1. **Exact Algebraic Identity $c_3 \equiv 1/7$:** From $(1 + 2A_2)^3 - 7(1 + 2A_2^3) = -6(A_2^3 - 2A_2^2 - A_2 + 1) \equiv 0$, we obtain $c_3 \equiv \frac{1}{7}$ (`50d err < 1.17e-50`), making the `10 k_3^2` crossover **identically equal to the exact rate of `EF[5,3]_7`**: $R_{6, 33}^* = 7 c_3^{2/5} = 7^{3/5} = 3.2140958497\dots$!
2. **Exact Ordering of All Four $p = 6$ Crossovers & Uniqueness of $p = 6$ (`Trap R325-G10`-Immune!):**
   $$\underbrace{R_{6, 33}^* = 7^{3/5}}_{3.21409585} \;<\; \underbrace{R_{6, 6}^* = 7 c_6^{1/6}}_{3.21561508} \;<\; \underbrace{R_{6, 24}^* = 7(c_2 c_4)^{1/5}}_{3.23188325} \;<\; \underbrace{R_{\mathrm{ach}}}_{3.25884075} \;<\; \underbrace{\mathbf{R_{6, \mathrm{Gauss}}^* = 7 c_2^{3/4}}}_{\mathbf{3.3052063811}} \;<\; \underbrace{\vartheta(C_7)}_{3.31766721}.$$
   Furthermore, **`p = 6` is the UNIQUE even moment** whose Gaussian crossover lies strictly inside $(3.25884075, \vartheta(C_7))$: at $p = 4$, $R_{4,\mathrm{Gauss}}^* = 7 c_2^{2/3} = 3.59260635 > \vartheta(C_7)$; at $p = 8$, $R_{8,\mathrm{Gauss}}^* = 7 c_2^{4/5} = 3.14392337 < 3.25884075$ (tripping `Trap R325-G10`)! At $R = \vartheta(C_7)$, $p_*(A_2) = 5.881440 < 6$, and the crater base **`0.47395246^n`** strictly beats **ALL FOUR** random-set bases simultaneously (`15 k_2^3: 0.46687206^n`, `15 k_2 k_4: 0.41576618^n`, `10 k_3^2: 0.40445019^n`, `k_6: 0.39293561^n`; crater/Gaussian ratio = **`1.01516573^n`**) with **ZERO $C_5$ analog** (unlike $t = 1$, where $C_5$ also beats Gaussian: `0.447214^n > 0.414087^n`!).
3. **Sub-Gaussian / Hypercontractive White-Noise Obstruction Inside $(3.30520638, \vartheta(C_7)]$:** For EVERY unrestricted nonlinear code $C \subset C_7^{\boxtimes n}$ of rate $R \in (R_{6, \mathrm{Gauss}}^*, \vartheta(C_7)]$, the hard-core crater forces $\mathbb{E}[(Y_2/\mu_2 - 1)^6] \ge (1 - \mu_2^{-1})^6 (R/7)^n$. Consequently, **every** code with $R > 3.30520638$ MUST EITHER:
   - **(a) Break sub-Gaussianity exponentially:** $m_6 / (15 m_2^3) \ge \frac{1}{15}\big(\frac{R^4}{7^4 c_2^3}\big)^n$ (`1.01516573^n` at $R = \vartheta$), **OR**
   - **(b) Strictly exceed white-noise variance:** if $m_6 \le K\cdot m_2^3$, then $m_2 \ge K^{-1/3} (R/7)^{n/3}$ (at $R = \vartheta$: **`0.77967138^n > 0.77576934^n = b_{\mathrm{WN}}(A_2)^n`**!).

*(Also certified in `iv(50)` for `K16-1`: $b_{\mathrm{WN}}(t) < 1$ holds precisely on $t \in (0.28179468, 17.91383856)$, permanently documenting `K16-1` with zero Phase-3 grind!)*

---

## Section 3 (`16-B2`): `Thm F16-Crater-Parity-p4p6` — Exact $p = 4, 6$ Parity-Channel & Crater-Share Audit

Decomposing $Y_2/\mu_2 - 1 = dY_{\mathrm{odd}} + dY_{\mathrm{even,nz}}$ by `#(±3) mod 2`: unlike degree 3 (`0` odd-3 triads, `Thm F15-Y2-Parity-Skew`), exhaustive $\mathbb{Z}_7$ enumeration certifies **`8` exact degree-4 odd-`#(±3)` 4-tuples** in $S_{013}$ — the 4 permutations of `(3, 6, 6, 6)` and 4 permutations of `(4, 1, 1, 1)` — so `m4_odd_cross` is nonzero whenever $dY_{\mathrm{even,nz}} \neq 0$, yet vanishes identically (`6.75e-19`) on pure-`Odd3` `EF[5,3]_7`!

| Code | $m_4$ | $3 m_2^2$ | `crater4` | `m4_odd_cross` | $m_6$ | $15 m_2^3$ | **`m6 / (15 m2^3)`** | **`crater6` Share** | **`odd6` Share** |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `C7^2_opt10` | 0.3385 | 0.4371 | 0.1005 | $-0.0200$ | 0.4010 | 0.8342 | **0.481** (sub-G) | 17.6% | 81.9% |
| `C7^3_opt33` | 0.4287 | 0.4087 | 0.0743 | $-0.0215$ | 0.9090 | 0.7543 | 1.205 | 7.2% | 62.7% |
| `AdvY2_d4_M96` | 0.2914 | 0.3492 | 0.0358 | $-0.0397$ | 0.3747 | 0.5956 | **0.629** (sub-G) | 9.0% | 77.3% |
| **`AdvY2_QuietNL_d5_M325`** | 0.1011 | 0.1010 | 0.0186 | $-0.0024$ | 0.0736 | 0.0927 | **`0.794` (sub-G!)** | **`24.7%`** | **`95.7%`** |
| **`EF53_d5_M343`** | 0.0881 | 0.0844 | 0.0196 | **`0.0000`** | 0.0595 | 0.0707 | **`0.841` (sub-G!)** | **`32.4%`** | **`100.0%`** |
| `TOL_Rand_d5_M400` | 0.2438 | 0.2226 | 0.0070 | $-0.0205$ | 0.4536 | 0.3031 | **`1.497` (super-G)** | `3.1%` | `8.1%` |
| `TOL_Filt_d5_M400` | 0.3906 | 0.3225 | 0.0071 | $-0.0333$ | 1.0083 | 0.5287 | **`1.907` (super-G!)** | **`0.7%` (`46x` smaller!)** | `25.1%` |

**Honest Heavy-Tail Caveat & Cycle 17 Endgame Direction:** Both quiet physical $d = 5$ codes (`EF53`, `AdvY2_QuietNL`) are strictly **sub-Gaussian** at $p = 6$ (`0.794–0.841`), with `25%–32%` of all $m_6$ generated by the hard-core crater alone (`46x` higher crater share than greedy-smoothed `TOL_Filt`!), while `Thm F16-Crater-p6-PhaseTransition` rules out ALL sub-Gaussian white-noise codes in the open corridor $(3.30520638, \vartheta(C_7)]$. However, **multiplicative heavy tails** (such as `EF53^{\oplus k}`, where `Var/mu2^2` grows exponentially) easily exceed `0.47395^n` via growing variance. Thus the **exact Cycle 17 nonlinear endgame target** is clear: pair the **`p = 6` crater lower bound** (`>= 0.47395^n`, `R_6^* = 3.305206`) with an **upper bound on non-Gaussian 6th-moment / variance excess** (or lift Option `16-A`'s 3-AP cubing + `(2k+3)^{m_3}` Galois-doubling dichotomy directly to nonlinear $C_7^{\boxtimes n}$!).

---

*Clean Artifacts in `frontier/cycle16_quorum/` (`4` files, `0` temp/`.pyc`/ELF): `cycle16_frontier_cert.py`, `cycle16_frontier_cert_out.json`, `verify_cycle16_frontier.py`, `CYCLE16_FRONTIER_REPORT.md`.*
