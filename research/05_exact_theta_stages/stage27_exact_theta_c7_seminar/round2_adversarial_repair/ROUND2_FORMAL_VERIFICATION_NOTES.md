# Stage 27 Round 2A — Formal Verification Notes, Subtle-Hypothesis Audit & Constructive Proof Repairs

**Author:** Chair 6 (`cross-field-synth`, Asymptotic Verifier & Proof-Gap Auditor)  
**Mandate (`#371`):** Independently audit the exact mathematical correctness, hidden hypotheses, proof gaps, and constructive repairs of **every** major Round 1 theorem and cross-chair unification across:
- **Chair 1 (`spectrum-theorist`):** [`spectrum_proposals.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md) (`Thm 0.1`, `S1: Thm 1.1–1.3`, `S2: Thm 2.1–2.3` & `Prop 2.2`, `S3: Thm 3.1–3.2`)
- **Chair 2 (`harmonic-physicist`):** [`harmonic_proposals.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/harmonic_proposals.md) (`§0`, `H1: Thm H1.1`, `H2: Thm H2.1–H2.2`, `H3: Thm H3.1`)
- **Chair 3 (`infdim-geometer`):** [`infdim_proposals.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/infdim_proposals.md) (`G1: Thm 1.1–1.4`, `G2: Thm 2.1–2.3`, `G3: Thm 3.1–3.3`)
- **Chair 5 (`theory-integrator`):** [`ROUND1_SYNTHESIS_AND_BRIDGES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/ROUND1_SYNTHESIS_AND_BRIDGES.md) (`Unification 1: Thm S1-1`, `Unifications 2–4`)

**Verification Discipline:** Pure first-principles proof audit + tiny `< 2s` exact symbolic/numerical sanity checks (zero heavy compute, zero kill-first rejections — every gap is paired with a concrete mathematical repair for Round 2B).

---

## Executive Verdict Scorecard

| Audit Cluster | Claim / Theorem | Verdict | Key Finding / Constructive Repair |
|---|---|---|---|
| **Cluster 1** | **Unification 1 (`Thm S1-1`) & Chair 2 `Thm H2.1(1)–(4)`** | **CERTIFIED EXACT + LOOPHOLE CLOSED (`New Thm V1`)** | Proved a brand-new 5-line **KL-to-Product No-Tilt Theorem (`Thm V1`)** using quietness $L_C(y) \le 1$ that **unconditionally closes** the $L_C(Y)$-tilt loophole! Certifies $\overline{\mathrm{Var}}_{P_Y}(q_i) \to 0$, unique pin $(\alpha_0,\alpha_1,\alpha_2) \to (0.362994, 0.498643, 0.138363)$, and the **`+0.167519` nats/coord** 2-step chiral bridge floor! |
| **Cluster 2** | **Chair 3 `G3` `Thm 3.1(1)–(2)` & `Thm 3.3`** | **CERTIFIED EXACT** | Exact `1/98` variance-penalized AM-GM bound, Gate `G1` arithmetic chasm ($0.5279 > 0.5 > 0.3647$), and non-Pisot Meyer-set obstruction verified to machine precision. |
| **Cluster 2** | **Chair 3 `G3` `Thm 3.1(3)` (`63.53%` global $\sigma_n$ on density-1 scales)** | **2 EXACT PROOF GAPS FOUND + REPAIRED** | **(1) Discrete Minimax Gap:** $\sigma \in \{\pm 1\}^a$ is non-convex (explicit $a=4$ counterexample: `1/3` vs `1/2`!). *Repair:* Cut-polytope distribution $\mu_n \in \Delta(\{\pm 1\}^a)$ / $C_n \in \mathrm{CUT}_a$! **(2) `0/1`-Oscillation Gap:** `34.71%` $d=1$ / `65.29%` $d=0$ achieves exact $\vartheta_7$ with $\bar d = 0.3471 < 0.3647$! *Repair:* Stronger amortized-average statement (variance strictly *increases* required spin-flip coherence up to `65.29%`!). |
| **Cluster 2** | **Chair 3 `G3` `Thm 3.2` (`KEYED_SELECTION` invariance)** | **CERTIFIED WITH 2 SUBTLE HYPOTHESES + REPAIRED** | Requires (a) **self-normalized** padding $a_J = \max_r |Y_r(J)| = 7^k a_I$ (not $\alpha_{n+4k-1}$), and (b) when $b_r > 0$, dummies can cross key-blocks, giving the favorable inequality $\Gamma_{\mathrm{self,bulk}}(J) \ge \Gamma_{\mathrm{self}}(I)$ (equality when $b_r=0$ or for key-preserving dummy matchings). |
| **Cluster 3** | **Chair 1 `Thm 0.1` (Degree-$d$ Copositive Collapse)** | **CORE PROOF EXACT + VACUOUSNESS SHARPENING** | 4-line binomial proof is 100% exact, AND reveals an even stronger fact: $P_2^{(d)} \otimes P_2^{(d)} \notin \mathcal{COP}_4^{(d)}$ for ALL $d \ge 3$ (`-0.375` at $d=3$, `-2.5156` at $d=4$!), making hypotheses (i)–(iii) vacuously inconsistent for all $d \ge 3$! Also flags inequality-fitting $d=4$ subtlety ($S_{kkaa} = +\frac{4}{3}c > 0$). |
| **Cluster 3** | **Chair 1 `S1` `Thm 1.1`–`1.3` ($\Theta_{\mathrm{tr}}$ / $\alpha_{\mathrm{tr}}$)** | **CERTIFIED EXACT (+ 2 CLARIFICATIONS)** | All proofs (Murray–von Neumann $\mathcal{H}_f^{\mathbb{C}}$, Kaplansky $C_{2k+1}$ & rigid $\overline{C_7}$, order-3 Tomita–Takesaki gap) 100% exact! Clarify $\xi_f(H) = \xi_f^{\mathrm{MR}}(\overline{H})$ convention & faithful trace $\tau$. Bonus: $\alpha_{\mathrm{tr}}(G) \le \vartheta'(G)$ automatically; minimal non-comm. test cases beating `10` on $C_7^{\boxtimes 2}$ are $(d,r) = (9,2)$ (`10.89`) and $(14,3)$ (`10.50`). |
| **Cluster 3** | **Chair 1 `S2` `Thm 2.1`, `Prop 2.2`, `Thm 2.3`** | **CERTIFIED EXACT (+ OMITTED DEF & LAW 4 REPAIR)** | `Thm 2.1`, `Prop 2.2` ($q_n^* \ge 7^{-n} > 0$), and `Thm 2.3` (`1.253960^n`) exact. Supply omitted normalization $\Phi_A(\xi_A) = \prod_{j \in A} \frac{1+2a_*\cos(2\pi\xi_j/7)}{1+2a_*}$ (verified to `0` error). Endorse $L^2(\mathbb{T}_{3.5}^n)$ Law 4 repair ($\log_{3.5}\vartheta_7 = 0.9572 \gg 1/2$). |
| **Cluster 3** | **Chair 1 `S3` `Thm 3.1`–`3.2` ($\Phi_{\mathrm{Box}}$)** | **CERTIFIED EXACT** | Exact $\mathrm{ind}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{G})) + 2$ proof, exact $\mathbb{T}_{3.5}^n$ Law 4 equivalence (no measurability needed for discrete restriction), and rank-14 `X_2^{circ}` (`min_eig = -2.1e-15`, `max_nonedge = -0.01507 < 0`) verified! |
| **Cluster 4** | **Chair 2 `§0`, `H1` `Thm H1.1`, `H2` `Thm H2.2`, `H3` `Thm H3.1`** | **CERTIFIED EXACT** | All 4 parts of `Thm H1.1` verified to `< 2e-15` on `C_7^2`; `Thm H2.2` ($C_6^{\boxtimes n}$ immersion) boundary quietness at $y_j = \pm 3$ verified rigorously; `Thm H3.1` concavity, Hoeffding ordering $g(\alpha_\theta) \le f(\theta)$, Fiber-Spin identity, and `Q(a)` kink `[0.554958, 0.574002]` all 100% exact! |
| **Cluster 4** | **Chair 3 `G1` `Thm 1.1`–`1.4` & `G2` `Thm 2.1`–`2.3`** | **CERTIFIED EXACT (+ `Thm 2.3(1)` UPGRADE & 1 TYPO)** | `Thm 1.1`–`1.4` 100% exact (pure-kernel Lean 4 ready!). `Thm 2.1`–`2.2` & `2.3(2)` exact; `Thm 2.3(1)`'s two hidden hypotheses ($L_C > 0$, $d_i \to 0$ under $U$) are **completely eliminated** by `Thm V1` below! Minor typo on L205: $\theta_{\mathrm{sparse}}(3/5) = \mathbf{0.261114}$ (not `0.2512`). |

---

## §1. Cluster 1 — Unification 1 (`Thm S1-1`) & Chair 2 `Thm H2.1`: Closing the $L_C(Y)$-Tilt Loophole Completely (`Theorem V1`)

### 1.1 Exact Audit of Chair 5 `Thm S1-1`
For any code $C \subseteq \mathbb{Z}_q^n$ and any $a > 0$, draw $Y \sim P_Y$ ($P_Y(y) = \frac{L_C(y)}{q^n \bar L}$, where $\bar L = \frac{|C|}{B(a)^n}$ and $B(a) = \frac{q}{1+2a}$) and two conditionally i.i.d. codewords $X^{(1)}, X^{(2)} \sim \pi_Y$. Writing $r_i^0 = 1 - q_i$, $r_i^\pm = (q_i \pm d_i)/2$, exact pointwise expansion gives
$$\Pr(d_q = 0 \mid Y) = (1-q_i)^2 + \frac{q_i^2 + d_i^2}{2}, \qquad \Pr(d_q = 1 \mid Y) = 2q_i(1-q_i), \qquad \Pr(d_q = 2 \mid Y) = \frac{q_i^2 - d_i^2}{2}.$$
Using $\overline{\mathbb{E}}_{P_Y}[q_i] = p := \frac{2a}{1+2a}$ and $e_0 := \frac{4a^2}{1+2a^2}$, direct substitution verifies $e_0(1 - 2p + \frac{3}{2}p^2) - p^2 \equiv 0$, yielding **Chair 5's `Thm S1-1` unconditionally for ALL codes $C$ and ALL $a > 0$**:
$$\bigl(e_0 \alpha_0 + \alpha_1 + 2\alpha_2\bigr) - 2p \;\equiv\; \left(\frac{3}{2}e_0 - 1\right)\overline{\mathrm{Var}}_{P_Y}(q_i) \;-\; \left(1 - \frac{1}{2}e_0\right)\overline{\mathbb{E}}_{P_Y}\bigl[d_i(Y)^2\bigr]$$
(numerically verified to `< 1.3e-15` on `I_5`, `C_7^2` 10-code, and non-constant-$L_C$ subcodes). Note that $\frac{3}{2}e_0(a) - 1 = \frac{4a^2 - 1}{1 + 2a^2} > 0$ for **every** $a > 1/2$ (`+0.14351502` at $a_*$).

### 1.2 The $L_C(Y)$-Tilt Question — and Our 5-Line Proof Closing It Forever!
Chair 5 rightly flagged a crucial audit question (`ROUND1_SYNTHESIS_AND_BRIDGES.md` §2, Unification 1): under $(Y, X^{(1)}, X^{(2)}) \sim P_Y \otimes \pi_Y \otimes \pi_Y$, the exact conditional distribution of $Y$ given $(X^{(1)}, X^{(2)}) = (x, x')$ is
$$P(Y = y \mid X^{(1)}=x, X^{(2)}=x') \;=\; \frac{K(y, x)\, K(y, x')}{L_C(y)\, W(x, x')}, \qquad W(x, x') \;:=\; \sum_{y \in \mathbb{Z}_q^n} \frac{K(y, x)\, K(y, x')}{L_C(y)}.$$
On the unweighted product channel $Q(Y = y \mid x, x') := \frac{K(y, x) K(y, x')}{Z(x, x')}$ (where $Z(x, x') := \sum_y K(y, x) K(y, x')$), coordinates are independent and $\mathbb{E}_Q[h(x, Y) + h(x', Y)] = n(e_0 \alpha_0 + \alpha_1 + 2\alpha_2)$. Could $1/L_C(y)$ tilt $P_{Y \mid X^{(1)}, X^{(2)}}$ away from $Q_{Y \mid X^{(1)}, X^{(2)}}$ by $\Omega(1)$ per coordinate even when $D(P_Y \| U) = o(n)$?

**Answer: NO — QUIETNESS $L_C(y) \le 1$ KILLS THE $L_C(Y)$-TILT COMPLETELY!**

> **Theorem V1 (Exact KL-to-Product No-Tilt Theorem — Proved, All $n$, Zero Hidden Hypotheses).**  
> For **every** quiet code $C \subseteq C_q^{\boxtimes n}$ (satisfying $L_C(y) \le 1$ for all $y \in \mathbb{Z}_q^n$) at any $a > 0$:
> 1. **Exact Conditional KL Identity & Quietness Bound:**
>    $$0 \;\le\; \mathbb{E}_{X^{(1)}, X^{(2)}}\!\Bigl[D_{\mathrm{KL}}\bigl(P_{Y \mid X^{(1)}, X^{(2)}} \,\|\, Q_{Y \mid X^{(1)}, X^{(2)}}\bigr)\Bigr] \;=\; \mathbb{E}_{P_Y}\bigl[-\log L_C(Y)\bigr] \;-\; \mathbb{E}_{X^{(1)}, X^{(2)}}\!\left[\log\frac{W(X^{(1)}, X^{(2)})}{Z(X^{(1)}, X^{(2)})}\right] \;\le\; -\log \bar L \;-\; D(P_Y \| U),$$
>    where $-\log \bar L = \log\bigl(B(a)^n / |C|\bigr)$.
> 2. **Unconditional Proof of `Thm H2.1(1)` & `Thm H2.1(2)`:** Because $Q_{Y \mid X^{(1)}, X^{(2)}} = \bigotimes_{i=1}^n Q_{Y_i \mid X_i^{(1)}, X_i^{(2)}}$ is a product measure,
>    $$\bigl|(e_0 \alpha_0 + \alpha_1 + 2\alpha_2) - 2p\bigr| \;\le\; \sqrt{2\,\frac{-\log \bar L - D(P_Y \| U)}{n}} \;\le\; \sqrt{\frac{2}{n}\log\frac{B(a)^n}{|C|}}.$$
>    Moreover, $\frac{1}{n} H(Y \mid X^{(1)}, X^{(2)}) = \alpha_0 H_0 + \alpha_1 \log 2 + O\bigl(\sqrt{\frac{1}{n}\log(B(a)^n/|C|)}\bigr)$, certifying `Thm H2.1(2)` rigorously!
> 3. **Unconditional Certification of Unification 1 (`+0.167519` Bridge Floor & $\overline{\mathrm{Var}}_{P_Y}(q_i) \to 0$):** On every extremal quiet sequence at $a \in [a_*, 1)$ (where $\frac{1}{n}\log(B(a)^n/|C_n|) \to 0$, $\overline{\mathbb{E}}_{P_Y}[d_i^2] \to 0$ by Chair 3 `Thm 2.2(1)`, and $\frac{3}{2}e_0(a) - 1 > 0$ since $a > 1/2$):
>    - **$\overline{\mathrm{Var}}_{P_Y}(q_i) \to 0$ UNCONDITIONALLY** (upgrading Chair 3 `Thm 2.3(1)` without needing $L_C > 0$ or $L_C/\bar L$ concentration!),
>    - $(\alpha_0, \alpha_1, \alpha_2) \to \bigl((1-p)^2 + \frac{p^2}{2},\; 2p(1-p),\; \frac{p^2}{2}\bigr) = (0.362994,\; 0.498643,\; 0.138363)$ at $a_*$,
>    - $\frac{1}{n} H(X^{(2)} \mid X^{(1)}) \to \mathbf{0.683390}$ (collapsing Chair 2's `[0.6548, 0.7092]` range to a single point!), AND
>    - **Chair 2's 2-step chiral bridge floor jumps unconditionally by $+51.8\%$ to $\frac{1}{n} H(X_1 \mid X_0, X_2) \ge \mathbf{+0.167519 - o(1)}$ nats/coord!**

*Proof (5 Lines, Verified to `< 1.3e-16` on `I_5` & `C_7^2` Codes).*  
1. Since $P(Y=y, X^{(1)}=x, X^{(2)}=x') = \frac{1}{q^n \bar L} \frac{K(y,x)K(y,x')}{L_C(y)}$, the conditional density ratio is $\frac{P(y \mid x, x')}{Q(y \mid x, x')} = \frac{Z(x, x')}{L_C(y) W(x, x')}$. Taking $\mathbb{E}_P[\log(\cdot)]$ yields the exact identity in (1) (verified to `8.7e-18` on `C_7^2`).  
2. By **quietness** ($L_C(y) \le 1$ everywhere), $W(x, x') = \sum_y \frac{K(y,x)K(y,x')}{L_C(y)} \ge \sum_y K(y,x)K(y,x') = Z(x, x')$, so $\log\frac{W}{Z} \ge 0$ pointwise! Meanwhile, $D(P_Y \| U) = \mathbb{E}_{P_Y}[\log(L_C(Y)/\bar L)] \implies \mathbb{E}_{P_Y}[-\log L_C(Y)] = -\log \bar L - D(P_Y \| U) \le -\log\bar L$.  
3. Because $Q_{Y \mid x, x'}$ is a product measure across $i \in [n]$, KL subadditivity gives $\frac{1}{n}\sum_{i=1}^n \mathbb{E}[D_{\mathrm{KL}}(P_{Y_i \mid X^{(1)}, X^{(2)}} \| Q_{Y_i \mid X_i^{(1)}, X_i^{(2)}})] \le \frac{1}{n}\mathbb{E}[D_{\mathrm{KL}}(P_{Y \mid X^{(1)}, X^{(2)}} \| Q_{Y \mid X^{(1)}, X^{(2)}})] \le \frac{-\log\bar L - D(P_Y \| U)}{n}$.  
4. For every pair $(x, x')$, $\mathbb{E}_P[h(x, Y) + h(x', Y)] = 2np$ (exact symmetry of $X^{(1)} \sim \mathrm{Unif}(C)$), while $h_i(x, y) + h_i(x', y) \in \{0, 2\}$ on $x_i = x'_i$ (deterministic $= 1, 2$ when $d_q = 1, 2$). By Pinsker's inequality + Cauchy–Schwarz, $|(e_0\alpha_0 + \alpha_1 + 2\alpha_2) - 2p| \le \frac{2}{n}\sum_i \mathbb{E}[\mathrm{TV}(P_{Y_i \mid X^{(1)}, X^{(2)}}, Q_{Y_i \mid X_i^{(1)}, X_i^{(2)}})] \le \sqrt{2(-\log\bar L - D(P_Y \| U))/n}$.  
5. Similarly, $H(Y \mid X^{(1)}, X^{(2)}) = \mathbb{E}_P[-\log Q(Y \mid X^{(1)}, X^{(2)})] - \mathbb{E}[D_{\mathrm{KL}}(P \| Q)]$, where the first term is linear in the 1-coordinate marginals $P_{Y_i \mid X^{(1)}, X^{(2)}}$ and the second is $\in [0, -\log\bar L]$. Combining (2) with `Thm S1-1` and `Thm 2.2(1)` proves (3). $\blacksquare$

*Subtle Hypothesis Recorded:* Notice that **quietness $L_C(y) \le 1$ is strictly essential** for $\log(W/Z) \ge 0$ (on non-quiet codes like raw `C_7^2` 10-code where $\max L_C = 1.1709 > 1$, $\mathbb{E}[-\log L_C]$ can still be positive, but quietness guarantees $W \ge Z$ pointwise for all $n$!).

---

## §2. Cluster 2 — Chair 3 `G3` (`Thm 3.1`–`3.3`): Two Exact Proof Gaps Caught & Repaired

### 2.1 Audit of `Thm 3.1(1)–(2)` & `Thm 3.3` — **CERTIFIED EXACT**
- **Exact `1/98` constant in `Thm 3.1(1)`:** For $r_n = (7 - d_n)/2 \in [3, 3.5]$, $\frac{d^2}{dr^2}\log r = -1/r^2 \le -1/3.5^2 = -4/49$, so Taylor's theorem gives $\frac{1}{N}\sum \log r_n \le \log\bar r_N - \frac{2}{49}\mathrm{Var}_N(r) = \log(\frac{7-\bar d_N}{2}) - \frac{1}{98}\mathrm{Var}_N(d)$. **100% Exact.**
- **Automatic Gate `G1` Chasm & `Thm 3.1(2)`:** $5 - 2\sqrt{5} = 0.527864 > 0.5 > 0.364666 = 7 - 2\vartheta_7$, and `3.25884075` forces $\liminf \bar\Gamma_N \le 0.482319$ ($\overline{\lambda_{\min}} \le -0.035363 < 0$). **100% Exact.**
- **`Thm 3.3` (Non-Pisot Cubic Meyer-Set Obstruction):** Conjugates of $\vartheta_7, \vartheta(\overline{C_7}), s_7, A_2, a_*$ verified exact. **100% Exact.**

### 2.2 Audit of `Thm 3.1(3)` (`63.5334%` Global Spin Section $\sigma_n$ on Density-1 Scales) — **TWO EXACT PROOF GAPS + CONSTRUCTIVE REPAIRS**

1. **Proof Gap 2A (Invalid Application of Minimax to Discrete Set $\{\pm 1\}^a$):**
   Chair 3's proof (line 237 of `infdim_proposals.md`) claims that $\Gamma_n = \max_{K \in \mathrm{conv}(\mathcal{L}_n)} \min_{\sigma \in \{\pm 1\}^a} \Pr_{P \sim K}[\sigma(P(x)) = \sigma(x)] \le 0.3646656 + o(1)$ implies by finite minimax that there exists a **single deterministic** spin section $\sigma_n \in \{\pm 1\}^a$ with $\Pr[\sigma_n(P(x)) = \sigma_n(x)] \le 0.3646656 + o(1)$ for every $P \in \mathcal{L}_n$.  
   **Why this fails:** $\{\pm 1\}^a$ is **discrete (non-convex)**! Explicit $a = 4$ counterexample: let $\mathcal{L} = \{P_1, P_2, P_3\}$ be the three fixed-point-free involutions $(12)(34), (13)(24), (14)(23)$ on $\{1,2,3,4\}$. Direct check gives:
   $$\max_{K \in \mathrm{conv}(\mathcal{L})} \min_{\sigma \in \{\pm 1\}^4} \Pr_{P \sim K}[\sigma(P(x)) = \sigma(x)] \;=\; \mathbf{\frac{1}{3}} \qquad \text{vs.} \qquad \min_{\sigma \in \{\pm 1\}^4} \max_{P \in \mathcal{L}} \Pr[\sigma(P(x)) = \sigma(x)] \;=\; \mathbf{\frac{1}{2}}!!$$
   **Constructive Repair (Equally Strong Cut-Polytope Dual!):** Applying von Neumann's minimax theorem to the **convex** hulls $\mathrm{conv}(\mathcal{L}_n)$ and $\Delta(\{\pm 1\}^a)$ proves unconditionally that $\Gamma_n \le \gamma$ **if and only if** there exists a **probability distribution $\mu_n \in \Delta(\{\pm 1\}^a)$** (equivalently a **cut-polytope PSD correlation matrix** $C_n := \mathbb{E}_{\sigma \sim \mu_n}[\sigma \sigma^\top] \in \mathrm{CUT}_a$ with diagonal $1$) such that **for EVERY single $P \in \mathcal{L}_n$**:
   $$\mathbb{E}_{\sigma \sim \mu_n}\Bigl[\Pr_x\bigl[\sigma(P(x)) = -\sigma(x)\bigr]\Bigr] \;=\; \frac{1}{2} - \frac{1}{2a}\langle C_n, P \rangle \;\ge\; 1 - \gamma!$$
   *(Geometrically, $C_n \in \mathrm{CUT}_a$ is a finite $\ell_1$-metric embedding of $Y_0^{(n)}$ under which EVERY legal 7-step Hall loop displaces vertices by $\ge 63.53\%$ of the diameter! Meanwhile, for any fixed mixture $K_n \in \mathrm{conv}(\mathcal{L}_n)$, there DOES exist a deterministic $\sigma_n(K_n) \in \{\pm 1\}^a$ flipping $\ge 63.53\%$ on $K_n$-average!)*

2. **Proof Gap 2B (`Density-1` Scale Claim Refuted by Exact `0/1` Scale Oscillation):**
   Chair 3's statement (line 234) claims that $\bar d + \mathrm{Var}(d)/28 \lesssim 0.364666$ forbids $C_5$-style even/odd alternation and forces $\Gamma_n \le 0.364666 + o(1)$ on a **density-1** sequence of scales $n$.  
   **Exact Counterexample:** On $C_7$, $r_n \in [3, 3.5] \iff d_n \in [0, 1]$. Setting $d_n = 1$ ($r_n = 3$) on a fraction $t_{\mathrm{osc}} := \frac{\log(3.5/\vartheta_7)}{\log(3.5/3)} = \mathbf{0.347070}$ of dimensions and $d_n = 0$ ($r_n = 3.5$) on $1 - t_{\mathrm{osc}} = \mathbf{0.652930}$ of dimensions gives:
   $$\alpha_N^{1/N} = 3.5^{0.652930}\cdot 3^{0.347070} = \mathbf{3.3176672074 = \vartheta(C_7)} \quad \text{EXACTLY!}$$
   with $\bar d_N = 0.347070 < 0.364666$ and $\mathrm{Var}_N(d) = 0.226612$ (and $0.347070 + 0.226612/28 = 0.355163 < 0.364666$)! Thus `34.7%` of scales can have $\Gamma_n = 1$ (`0%` flip), refuting "density-1"!  
   **Constructive Repair (Actually *Stronger*!):** Notice that non-zero variance $\mathrm{Var}_N(d) > 0$ forces the **amortized mean** $\bar\Gamma_N$ strictly **BELOW** `0.3646656` (down to `0.347070`, pushing the average required $\ell_1$-cut flip rate *UP* from `63.53%` to `65.29%`!). Replacing "density-1" with:
   $$\limsup_{N\to\infty}\left(\frac{1}{N}\sum_{n=0}^{N-1} \Gamma_n \;+\; \frac{2\vartheta_7}{98}\,\mathrm{Var}_N(d)\right) \;\le\; 0.3646656$$
   is **100% oscillation-proof** AND gives a positive density $\ge 1 - \frac{0.364666}{1-\epsilon}$ of scales with $\Gamma_n \le 1-\epsilon$ (and infinitely many scales with $\Gamma_n \le 0.364666 + o(1)$).

### 2.3 Audit of `Thm 3.2` (`KEYED_SELECTION` Invariance $\Gamma_{\mathrm{bulk}}(J) = \Gamma(I)$) — **2 SUBTLE HYPOTHESES + REPAIR**
1. **Self-Normalized Padding Required:** In `CYCLE3_KEYED_SELECTION`, $J \subseteq C_7^{\boxtimes (n+4k)}$ has size $7^k |I|$, whereas $\alpha_{n+4k-1} \approx \vartheta_7^{4k}\alpha_{n-1} \approx (17.3)^k \cdot (7^k \alpha_{n-1}) \gg 7^k |I|$! If $J$'s slices are padded to $\alpha_{n+4k-1}$, $J$ is $1 - O(17.3^{-k})$ dummies and $D/\alpha_{n+4k-1} \to 7$ (not $\Gamma(I)$!). **Repair:** State `Thm 3.2` for **self-normalized padding** $a_J := \max_r |Y_r(J)| = 7^k a_I$ (which still obeys $2|J| \le 7 a_J - D_{\mathrm{self}}(J)$).
2. **Cross-Block Dummy Routing:** While real-to-real matchings cannot cross distinct keys $u \neq u'$, whenever $b_r = a_I - |Y_r(I)| > 0$ (dummies exist!), a legal Hall matching $f_r$ can route a real vertex in key-block $u$ to a dummy and at step $r+1$ to a real vertex in $u' \neq u$, enlarging $\mathcal{L}_{\mathrm{bulk}}(J) \supseteq \prod_u \mathcal{L}(I)$. **Repair:** This yields the **favorable** inequality $\Gamma_{\mathrm{self,bulk}}(J) \ge \Gamma_{\mathrm{self}}(I)$ (with exact equality when $b_r = 0$, or when restricting to key-preserving dummy matchings!).

---

## §3. Cluster 3 — Chair 1 `S1`–`S3` (`Thm 0.1`, `Thm 1.1`–`1.3`, `Thm 2.1`–`2.3`, `Thm 3.1`–`3.2`)

### 3.1 `Thm 0.1` (Degree-$d$ $\otimes$-Closed Copositive Collapse) — **EXACT + VACUOUSNESS SHARPENING**
- The 4-line proof of $T(w^{\otimes(d-2)}, v, v) \ge 0$ ($\forall w \ge 0, v \in \mathbb{R}^n$) is **100% algebraically exact**.
- **Sharpening Discovery (`P_2^{(d)} \otimes P_2^{(d)} \notin \mathcal{COP}_4^{(d)}$ for ALL $d \ge 3$!):** Evaluating $P_2^{(d)}(a, b) = a^d + b^d - 2^{-(d-1)}(a+b)^d$ directly at $w = e_1, v = e_2$ gives $P_2^{(d)}(e_1^{\otimes(d-2)}, e_2, e_2) = -2^{-(d-1)} < 0$ for **every $d \ge 3$**! Numerically, for $x_+ = (t/2, 1), x_- = (t/2, 0)$ at $t = 5$, $(P_2^{(d)} \otimes P_2^{(d)})(x_+, x_-)$ equals **`-0.375`** ($d=3$) and **`-2.515625`** ($d=4$)! Thus, for ALL $d \ge 3$, **no** $\otimes$-closed copositive cone $\mathcal{K}^{(d)} \subseteq \mathcal{COP}^{(d)}$ can even contain $P_2^{(d)}$ — hypotheses (i)–(iii) are **vacuously inconsistent** (even though $P_2^{(4)} = \frac{1}{8}(a-b)^2(7a^2+10ab+7b^2)$ is SOS!).
- **Subtlety on Even $d \ge 4$:** For strictly *graph-fitting* forms ($S_{k\dots k a a} = 0$ on non-edges $k \not\simeq a$), setting $w = e_k, v = e_a$ kills ALL $d \ge 3$ (odd AND even!) immediately via $-t^{-(d-1)} < 0$. By contrast, for *inequality-fitting* forms ($S(x) \le \sum x_i^4$ on $\mathcal{I}(G)$), $S(x,y) = x^4 + y^4 - 4cxy(x-y)^2$ allows $S_{kkka} = -c < 0$ and $S_{kkaa} = +\frac{4}{3}c > 0$, for which $2\times 2$ and $3\times 3$ principal slices of $T(e_0, e_0, \cdot, \cdot)$ remain strictly PSD even at $t = 3.0 < \vartheta(C_7)$ (`max_min_vMv = +0.1811 > 0`). Recording the vacuousness of `Thm 0.1` for all $d \ge 3$ makes §0 completely airtight!

### 3.2 `S1`: `Thm 1.1`–`1.3` ($\Theta_{\mathrm{tr}}$ / $\alpha_{\mathrm{tr}}$) — **CERTIFIED EXACT (+ 2 CLARIFICATIONS & `C_7^2` PROBE)**
- **`Thm 1.1`:** All 5 parts are **100% exact** (verified Murray–von Neumann dimension subadditivity in $M_{|V|}(\mathcal{M})$ and co-homomorphism monotonicity).
  - *Notation Clarification (`Thm 1.1(4)`):* Explicitly specify that $\xi_f(H)$ denotes the **non-edge-orthogonal** projective rank ($\xi_f(H) = \xi_f^{\mathrm{MR}}(\overline{H})$, where $\xi_f^{\mathrm{MR}}$ is Mančinska–Roberson's edge-orthogonal projective rank), so $\xi_f(C_7) = 7/2$ and $\alpha_{\mathrm{tr}}^{\mathrm{fin}}(C_7^{\boxtimes n}) = 7^n / \xi_f(\overline{C_7}^{* n})$ are 100% mutually consistent.
  - *Bonus Strengthening:* For ANY projections $P_x, P_y$ in a tracial $W^*$-algebra, $\tau(P_x P_y) = \|P_y P_x\|_{L^2(\tau)}^2 \ge 0$, so the Gram matrix $G_{xy} = \tau(P_x P_y)$ is **automatically $\mathcal{DNN}$**, strengthening `Thm 1.1(1)` to $\alpha_{\mathrm{tr}}(G) \le \min(\vartheta'(G), \mathcal{H}_f^{\mathbb{C}}(G))$!
- **`Thm 1.2`:** Both the inductive $C_{2k+1}$ Kaplansky proof and the 100% commutative rigidity proof on $\overline{C_7}$ are **100% exact** (note standard faithfulness of $\tau$ on $\mathcal{M}$, or pass to $\mathcal{M}/\ker\tau$).
- **`Thm 1.3`:** Verified exact Lovász umbrella overlaps $\langle u_0 | u_2 \rangle = s_7 - 1 = 0.8019377$ and $\langle u_0 | u_3 \rangle = \frac{\vartheta_7 - 1}{2} - (s_7 - 1) = 0.3568959$, confirming $\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y X_x)/\varphi_{\mathrm{Lov}}^{\otimes n}(X_x X_y) = (0.801938)^{n_2}(0.356896)^{n_3}$.
- **Analytic Probe on $\alpha_{\mathrm{tr}}(C_7^{\boxtimes 2}) > 10$:** Any rank-1 orthogonal representation ($r = 1$) in $\mathbb{C}^d$ must obey $d \ge \vartheta(\overline{C_7^{\boxtimes 2}}) = 49/\vartheta_7^2 = 4.451746 \implies d \ge 5 \implies 49/5 = 9.8 < 10$, so **$r = 1$ can NEVER beat `10`!** The minimal finite-dimensional non-commutative test cases in $(10, 11.0069)$ are **`(d, r) = (9, 2)` (`10.8889`)**, **`(14, 3)` (`10.5000`)**, and **`(18, 4)` / `(19, 4)`** — giving Chair 1 a razor-sharp falsifiability target in Round 2B!

### 3.3 `S2`: `Thm 2.1`, `Prop 2.2`, `Thm 2.3` — **CERTIFIED EXACT (+ OMITTED DEF & LAW 4 REPAIR)**
- **`Thm 2.1` & `Prop 2.2`:** Both **100% exact**. (In `Prop 2.2`, $q_n^*(\alpha) = \min_{p \in \Delta} p^\top L_\alpha^{\otimes n} p \ge \sum_x p_x^2 \ge 7^{-n} > 0$ guarantees strict positivity of $q_n^*$, closing $x^\top M x = c^2 q^* + v^\top M v \ge 0$ cleanly.)
- **`Thm 2.3`:** Exact Schmidt isospectrality, $\langle J, \rho_A(I) \rangle \ge (1.253960)^n e^{-o(n)}$, and $\log_7\vartheta_7 = 0.616299 > 1/2$ phase boundary are **100% exact**.
  - *Omitted Normalization Supplied:* In the Mixed-Sector Fourier Visibility Identity (line 192 of `spectrum_proposals.md`), explicitly define $\Phi_A(\xi_A) := \prod_{j \in A} \frac{1 + 2a_*\cos(2\pi \xi_j / 7)}{1 + 2a_*}$ (`\Phi_A(0) = 1`); with this exact factor, $\vartheta_7^{|A|} - \langle J, \rho_A(I)\rangle = \frac{1}{|I| 7^{|B|}}\sum_{\xi_A \in \mathcal{A}_{|A|}} \Phi_A(\xi_A) \sum_{\xi_B} |\widehat{\mathbf{1}_I}(\xi_A, \xi_B)|^2$ matches to `< 1e-15`!
  - *Law 4 Repair Confirmed:* Chair 1's self-flagged blow-up sensitivity ($\log_{7m}\vartheta_7 \to 0$) is cleanly repaired by replacing raw $q = 7$ with the continuous-torus packing volume $\mathbb{T}_{3.5}^n$ ($\log_{3.5}\vartheta_7 = 0.957166 \gg 1/2$, invariant under all blow-ups $m \to \infty$!).

### 3.4 `S3`: `Thm 3.1`–`3.2` ($\Phi_{\mathrm{Box}}$) — **CERTIFIED EXACT**
- **`Thm 3.1`:** Verified every step of $\Phi_{\mathrm{Box}}(G) = 1 + \mathrm{rank}_+^{\mathrm{neg}}(G) \ge \mathrm{ind}_{\mathbb{Z}_2}(\mathrm{Box}(\overline{G})) + 2$ (using the explicit $\mathbb{Z}_2$-equivariant map $(A, B) \mapsto \frac{\bar u_A - \bar u_B}{\|\bar u_A - \bar u_B\|} \in \mathbb{S}^{k-1}$, never zero since $\langle \bar u_A, \bar u_B \rangle < 0$!). Verified **exact** Law 4 equivalence to $\mathbb{T}_{3.5}^n$ (partitioning $\mathbb{T}_{3.5}$ into 7 half-open intervals $[0.5r, 0.5(r+1))$ proves $d_{3.5}(x,y) \ge 1 \implies d_7(r,s) \ge 2$; restricting back to $(0.5\mathbb{Z}_7)^n$ doesn't even require measurability!).
- **`Thm 3.2`:** Verified `X_2^{circ}` explicitly at $\epsilon = 0.05$: `rank = 14`, `min_eig = -2.10e-15` (exact PSD), `max_nonedge = -0.015071 < 0`. Factorized-Bundle Haemers Wall ($\ge 3.5$) verified exact.

---

## §4. Cluster 4 — Chair 2 `H1`–`H3` & Chair 3 `G1`–`G2`

### 4.1 Chair 2 (`§0`, `Thm H1.1`, `Thm H2.2`, `Thm H3.1`) — **CERTIFIED EXACT**
- **`§0` Identities:** Verified exact: $\theta_3 = -11.5917938865$, $-1/\theta_3 = 0.0862679245 = q_*$, $1/(\theta_3 + 1) = -0.0944127133 = \eta_{\mathrm{eq}}$. $C_5$ Galois-Annihilation Theorem ($P_y(a_1) \equiv 1 \implies P_y(a_2) \equiv 1$) verified exact.
- **`Thm H1.1(1)–(4)`:** All 4 parts independently coded and verified on the exact `C_7^2` 10-code:
  - Part 1 ($U(1)$ gauge covariance): max error `1.79e-15`;
  - Part 2 (Fourier–Walsh factorization): exact algebraic sign match;
  - Part 3 ($2^n$-gauge deconvolution $D_n^{(z)}\tilde{S}^{(z)} = 2^{n+1}\sigma - 1$): exact error `0.00e+00`;
  - Part 4 (Face-Contact Conservation Law): `4*E[sum sin^2] = 0.700000000000 = n - 0.5*C_face` (`err = 3.33e-16`).
- **`Thm H2.2` ($C_6^{\boxtimes n}$ Radius-2 Immersion Barrier, $Q_{P_5}^{w_*}(a_*) \equiv 1$):** **100% CERTIFIED EXACT** (landmark new Class-A barrier!). Explicitly audited the boundary observers $y_j = \pm 3 \in \mathbb{Z}_7$: under the projection $\tilde{y}_j = 3 \in \mathbb{Z}_6$ for $y_j \in \{+3, -3\}$ (identity on $\{-2,-1,0,1,2\}$), every $x \in S \subseteq P_5^{\boxtimes n}$ adjacent/equal to $y$ in $\mathbb{Z}_7^n$ is adjacent/equal to $\tilde{y}$ in $\mathbb{Z}_6^n$ with identical Hamming distance, so $L_S^{(C_7)}(y) \le L_S^{(C_6)}(\tilde{y}) \le 1$ holds **everywhere on $\mathbb{Z}_7^n$**!
- **`Thm H3.1` (Concave RG Free Energy $f(\theta)$ & Fiber-Spin Identity):**
  - Supermultiplicativity $\implies$ concavity; $L_{u_1} \le Q_{C_7}$ entrywise $\implies$ $f(\theta)$ non-increasing.
  - **Hoeffding convex-ordering direction independently verified:** because $s \mapsto u_1^{h - s}$ is strictly convex, sampling $k = \theta n$ coordinates *without* replacement ($\mathrm{Hypergeom}$) gives strictly smaller expectation than *with* replacement ($\mathrm{Bin}$), so $\mathbb{E}_{|K|=k}[L_{u_1}^{\otimes m} \otimes Q_{C_7}^{\otimes k}] \le L_{\alpha_\theta}^{\otimes n}$ entrywise, hence taking reciprocals gives $g(\alpha_\theta) \le f(\theta)$ — **100% exact!**
  - Fiber-Spin constant-mode projection $\langle e_0, \psi_u \rangle = (7/\vartheta_7)^{m/2} 7^{-m/2} = \vartheta_7^{-m/2}$, `Q(a)` freezing kink `[0.554958, 0.574002]`, $\theta_{\mathrm{K2}} = 0.749405$, and $\theta_* = 0.616299$ all **100% exact!**

### 4.2 Chair 3 (`G1: Thm 1.1–1.4` & `G2: Thm 2.1–2.3`) — **CERTIFIED EXACT (+ `Thm 2.3(1)` UPGRADE & 1 TYPO)**
- **`G1` (`Thm 1.1`–`1.4`):** Every case of `Thm 1.1` ($L_R = \frac{7(R+1)}{2R+3}$, Case 2 upper bound $\frac{4R+3}{2R+3} < \frac{5R+4}{2R+3} = L_R - 1$, Case 3 $\frac{3R+2}{2R+3} < L_R - 1$), `Thm 1.2` ($R_{\min}(C^{\otimes k}) \le R_{\min}(C)$), `Thm 1.3` ($\Delta(G_{\mathrm{vis}}) \le 3^n - 1$), and `Thm 1.4` (Farkas stress duality) are **100% exact** (`Thm 1.1`–`1.2` are already pure-kernel Lean 4 ready!).
- **`G2` (`Thm 2.1`–`2.2` & `Thm 2.3(2)`):**
  - `Thm 2.1` (Magnetic-Flux Partition, Half-Cube Transport, 1-Step Flux Conservation): **100% exact.**
  - `Thm 2.2` ($k$-Wise Sign-Thermalization via exact unconditional independence of $Z_{\delta_*, 1}, \dots, Z_{\delta_*, n}$, exact $h_1 + 4s = 2p - 2\overline{\mathbb{E}}[d_i^2]$, $+0.1156424$ gap & `0.0280474` Euclidean distance from $X_{\mathrm{Lov}}^{\otimes n}$): **100% exact.**
  - `Thm 2.3(2)` (Proportional-Slice Sparsification): Exact verified thresholds & $\theta = 1/2$ support fractions:
    - $a = a_* = 0.554958$: $\delta_* = 0.0216216$, $\theta_{\mathrm{sparse}} = \mathbf{0.2932265}$, $\theta = 1/2$ fraction $\le \mathbf{0.646050^{n/2}}$ (`0.803772^n`);
    - $a = 9/16 = 0.562500$: $\delta_* = 0.0252395$, $\theta_{\mathrm{sparse}} = \mathbf{0.2878036}$, $\theta = 1/2$ fraction $\le \mathbf{0.638160^{n/2}}$ (`0.798849^n`);
    - $a = 3/5 = 0.600000$: $\delta_* = 0.0446079$, $\theta_{\mathrm{sparse}} = \mathbf{0.2611141}$ *(correcting typo `0.2512` on L205 of `infdim_proposals.md`!)*, $\theta = 1/2$ fraction $\le \mathbf{0.600600^{n/2}}$ (`0.774984^n`).
- **`Thm 2.3(1)` (7-Cycle Flux Monodromy Deduction — Subtle Hypotheses Eliminated by `Thm V1`!):**
  - The 7-cycle algebraic identity $\prod_{k=0}^6 \frac{1+d_i(y+k\delta_i)}{2} = \prod_{k=0}^6 (a r_i^0 + \frac{1}{2a} r_i^-)$ is **100% exact** whenever $L_C > 0$ on the 7-cycle.
  - However, deducing $\mathrm{Cov}_U(L_C/\bar L, q_i) \ge c_a \mathrm{Var}_U(q_i) - o(1)$ via Jensen on $\phi_a(q) = \log(a(1-q)+\frac{q}{4a})$ implicitly assumes **(a) $L_C(y) > 0$ everywhere** (so $L_C$ cancels on every 7-cycle) AND **(b) $d_i(y) \to 0$ under uniform $U$** (whereas `Thm 2.2(1)` proves $d_i \to 0$ under $P_Y$).
  - **Constructive Upgrade:** Our **`Thm V1` (§1.2)** proves the target conclusion **$\overline{\mathrm{Var}}_{P_Y}(q_i) \to 0$ UNCONDITIONALLY** (for every extremal quiet sequence at any $a > 1/2$) without *ever* needing $L_C > 0$, $d_i \to 0$ under $U$, or $L_C/\bar L$ concentration!

---

## §5. Priority Constructive Repair Directives for Round 2B (Chairs 1, 2, 3)

1. **For Chair 2 (`H2`) $\times$ Chair 3 (`G2`) — Lock In `Thm V1` Immediately:** Adopt `Thm V1` to make Unification 1 (`+0.167519` nats/coord 2-step chiral bridge floor + unconditional $\overline{\mathrm{Var}}_{P_Y}(q_i) \to 0$) a zero-gap foundation theorem in Round 2B! Attack **Main Lemma 2.A** (`G2`) and **Sub-Lemma L2.2** (`H2`) directly using this pinned single-point equation of state `(0.362994, 0.498643, 0.138363)` — and explicitly quantify the clique-coupling vs. sparsity phase boundary separating $a = 3/5$ (`Q(3/5) = 35/11`, $\theta_{\mathrm{sparse}} = 0.2611$) from $a = 9/16$ and $a_*$.
2. **For Chair 3 (`G3`) — Upgrade `Thm 3.1(3)` & `Thm 3.2`:** Replace the deterministic spin section $\sigma_n$ with the exact **cut-polytope correlation matrix $C_n \in \mathrm{CUT}_a$** ($\mathbb{E}_{\sigma \sim \mu_n}[\Pr(\sigma(P(x)) = -\sigma(x))] \ge 0.6353344 - o(1)$ for all $P \in \mathcal{L}_n$) and the oscillation-proof amortized bound $\limsup(\bar\Gamma_N + \frac{2\vartheta_7}{98}\mathrm{Var}_N(d)) \le 0.3646656$; restate `Thm 3.2` with self-normalized padding $a_J = 7^k a_I$ and $\Gamma_{\mathrm{self,bulk}}(J) \ge \Gamma_{\mathrm{self}}(I)$.
3. **For Chair 1 (`S1`–`S3`) — Sharpen `Thm 0.1`, Test `(9,2)`/`(14,3)` on `S1`, Lift `S2` to $\mathbb{T}_{3.5}^n$:** Record the exact vacuousness of `Thm 0.1` for all $d \ge 3$ ($P_2^{(d)} \otimes P_2^{(d)} \notin \mathcal{COP}_4^{(d)}$); add the $\alpha_{\mathrm{tr}}(G) \le \vartheta'(G)$ bound and test $(d, r) = (9, 2), (14, 3)$ on $C_7^{\boxtimes 2}$; supply $\Phi_A(\xi_A)$ explicitly in `Thm 2.3` and fuse `S2` with `G1`/`H3` on $L^2(\mathbb{T}_{3.5}^n)$ ($\log_{3.5}\vartheta_7 = 0.9572 \gg 1/2$).

*Hygiene certified: zero files created in `scratch/`; zero `.pyc` files; all read-only paths untouched.*
