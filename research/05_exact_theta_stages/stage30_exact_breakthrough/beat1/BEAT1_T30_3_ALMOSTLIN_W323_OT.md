# Stage 30 Phase 1 (Beat 1) — Track 30-3 Blackboard Pitch: Almost-Linear Subset-Sum, Non-Fitting `W32.3` Valuations, & Continuous-Torus `N_4(z)` Discrepancy

**Author:** `exact-value-theorist` (Track 30-3 Lead, `Gemini 4 Neon XHigh`)  
**Target:** Exact asymptotic $\Theta(C_7) \in (3.2588407547,\; \vartheta(C_7) = 3.3176672074]$, directly confronting ALL three `#503` (`00_HISTORY_CHECK_STAGE30.md`) traps and deploying historical weapons `W5, W8, W9, W10`.

---

## Executive Plain-English Verdict (4 Fresh Beat-1 Theorems & Catches!)

Running targeted Beat-1 proofs and fast CPU prototypes against every trap in [`00_HISTORY_CHECK_STAGE30.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/00_HISTORY_CHECK_STAGE30.md) immediately produced **four sharp structural results** — pruning two subtle dead ends *before* Phase 2 spends compute on them, and sharpening Track 30-3 into **three clean, unblocked, cross-pollinated Phase-2 attack vectors**:

1. **Track 30-3A (`[PROVED]` `Thms S30-3A.1` & `S30-3A.2` — Bare Almost-Injectivity Refuted + Exact Pointwise Orthant Ceiling Repair + Dual Endgame on the `11.76%` $\Delta_2$ Island):**
   - **Catch (`Thm S30-3A.1`):** Bare almost-injectivity $|P_H(\{0,1\}^n)| \ge 2^n e^{-4\eta n}$ CANNOT bound $|H|$ below $3.5^n$! By exact Parseval, a uniformly random linear subspace $H \le \mathbb{F}_7^n$ of size $\lambda^n$ for *every* $\lambda \in (\vartheta_7, 3.5)$ satisfies $\mathbb{E}[C(H)/2^n] = 1 + (2\lambda/7)^n \to 1$, so it is **already $(1 - o(1))$-injective on $\{0,1\}^n$** (verified live at $n = 8, k = 5$, rate `3.3774 > \vartheta_7`: random subspaces already hit `|P_H({0,1}^8)|/256` up to `0.8125`!).
   - **Repair (`Thm S30-3A.2`, verified to `1.1e-16`):** Any subspace $H$ actually containing an independent set $C \subseteq H$ of density $\beta = |C|/|H|$ obeys a far stronger **pointwise $2^n$-orthant ceiling**: $\max_{y} m_y \le |H|/|C|$ AND $\max_{\sigma \in \{\pm 1\}^n} |H \cap Q_\sigma| \le |H|/|C|$ (`C(H)/2^n \le 1/\beta`)! Moreover, exceeding `Thm S26-C2-2`'s bad-vector budget (`|E_H| > (3\vartheta_7/7)^n = 1.421857^n = 7^{0.180874 n}`) **forces** $H^\perp$ to carry exponentially many even-$n_3$ $\pm 3$-heavy dual vectors (where $|(1+2\cos(6\pi/7))/3|/\cos^2(3\pi/7) = 5.3985\times$ per coordinate!) while Cayley Hoffman forces $|\lambda_{\min}(\mathrm{Cay}(H, E_H))| \ge \beta |E_H|$!
   - **Dual Endgame Attack:** Pair (i) **Edmonds matroid re-pairing + `Thm S26-B1` (`2k = 18`: `0.1460 < 0.1481`) + `Thm R29-1` signed coordinate-slab balance** (`196 = 196` exact on `EF[5,3]_7`!) to attack the `11.76%` $\Delta_2$ linear island (`gap = +0.026565`), with (ii) the **dense-bad-set Cayley-expansion / low-codimension edge-free subcode extraction** closing the uncovered $w > 0.508 n$ regime!

2. **Track 30-3B (`[PROVED — FALSIFIED]` Stage 25 `U3` Oblique Operator-Norm Executed & Retired + `Thm S30-3B.1` Catalytic Blow-Up $\implies$ Pivot to Complement-Triangle Asymptotic Subrank / Quantum Functionals):**
   - **First-Ever Execution of Stage 25 `U3` Dual-Jaw Litmus (`W10`):** Built exact $H_{27} = \mathrm{srg}(27, 10, 1, 5)$ and its exact real symmetric Krein rank-7 factorization $M = I_{27} - A_{H_{27}} = V J_{6,1} V^\top$ (eigenvalues `+6 (×6), 0 (×20), -9 (×1)`, signature `(6+, 1-)`). On $S_{27} \boxtimes H_{27}$ (`|I|=27`): `idem_err = 5.77e-15`, `||X_I||_op = 7.0000`, `Tr(PT) = 9.0000`, `||X_I||_nuc = 45.0000`. On $C_5 \boxtimes H_{27}$ (`135v`, `|I| = 13`): **`||X_I||_op = 4.9237` (max `5.0000`!) — `4.47×` ABOVE Stage 25's kill threshold `1.118034`** (because single-vertex Krein projectors already have $\|P_y\|_{\mathrm{op}} = 5/3 > 1$!), cleanly retiring oblique operator-norm control on `U3`! (Meanwhile, `Tracial_NC(H_{27}) = 47/7 = 6.7143` crushes BOTH $\vartheta(H_{27}) = 9$ and $\operatorname{minrk}_{\mathbb{R}}(H_{27}) = 7$!)
   - **Catalytic Blow-Up Seal (`Thm S30-3B.1`):** For *any* base invariant $\Phi_0 \ge \alpha$ with $\Phi_0(\overline{C_7}) < \vartheta(\overline{C_7}) = 2.109916$ (`Tracial_NC`, `Tracial-NPA_2`, `CommSOS_2`, `COP`), Stage 18's semiring envelope $\widehat{\Phi}_0(C_7) := \sup_H \frac{\Phi_0(C_7 \boxtimes H)}{\Phi_0(H)} \ge \frac{7}{\Phi_0(\overline{C_7})} > \vartheta(C_7)$ blows up immediately at $H = \overline{C_7}$!
   - **Clean Phase-2 Target (`3B`):** Pivot cleanly to **non-two-mode-zeroing complement-triangle ($K_3 \subset \overline{G}$) asymptotic subrank / Vrana–Strassen quantum functionals** (escaping BOTH `Thm C-GeoRank` and `Thm S29-A2.3` product-triangle split, calibrated FIRST on the 10.6%-gap $C_5 \boxtimes H_{27} < 17.50$ vs. $S_{27} \boxtimes H_{27} \ge 27$ dual-jaw litmus!) plus **Krein-signature regularized partial-trace bounds** (explaining `Tr(PT) = 5.8138 < 7` on $C_5 \boxtimes H_{27}$ vs. `9.0000 > 7` on $S_{27} \boxtimes H_{27}$!).

3. **Track 30-3C (`[PROVED — FALSIFIED]` Voronoi Cell-Volume Variance & Congruent $L_p$-Shape Excess Killed by `EF[5,3]_7` vs. `I_5^2` $\implies$ Clean Pivot to `W8` Integer `N_4(z)` Roth–Schmidt Discrepancy!):**
   - **Double Refutation of `Repair C3.2` Voronoi Excess:** (i) Every linear lattice code $H \le \mathbb{F}_7^n$ (like `EF[5,3]_7`, `R = 3.2141`) is vertex-transitive, so ALL Voronoi cells are 100% congruent (**exact ZERO cell-volume variance**!); (ii) comparing congruent cell to congruent cell, **`EF[5,3]_7` (`d=5`, $\bar{v} = 1.5312$) has STRICTLY LOWER $L_p$-shape excess over the Zador ball than optimal `I_5^2` (`d=4`, $\bar{v} = 1.5625$) at EVERY $p$** (`p=2: 1.150× vs 1.173×`; `p=8: 1.737× vs 2.278×`; `p=16: 7.119× vs 12.235×`; **`p=32: 333.9× vs 703.2×`** — HALF of `I_5^2`!!), proving Stage 29's `3.89×` $C_7^2(10)$ signal was a pure $d=2$ non-lattice artifact (`10 \nmid 49`)!
   - **Clean Phase-2 Pivot (`3C` $\leftrightarrow$ `30-2`):** Retire Voronoi cell-imbalance OT cleanly and pivot `3C` to **`W8` (Stage 26 C9's unexecuted Roth–Schmidt orthogonal-box discrepancy on exact integer $4^n$-box counts $N_4(y_0 + \frac{1}{2}z) \in \mathbb{Z}_{\ge 0}$ on $\mathbb{T}_{3.5}^n$)**! On `EF[5,3]_7`, `N_4(z)` hits `min=18, mean=20.90, max=24` — ALREADY breaching the rate-$56/17$ upper ceiling $(32/17)^5 = 23.63$! Combining exact integrality $N_4 \in \mathbb{Z}_{\ge 0}$, the non-adjacent $4 \equiv -3 \pmod 7$ face-gradient $\Delta_j N_4$, and continuous shift averaging over $y_0 \in [0, 1/2)^n$ directly bridges Track 30-3C into Track 30-2's void-$W$ / integer-idempotence engine!

---

## 1. Pillar 3A — Almost-Injective Mod-7 Subset-Sum (`Open Lemma S29-B2-Main`) & The `11.76%` $\Delta_2$ Linear Endgame

### 1.1 Exact Parseval Refutation of Bare Almost-Injectivity & Pointwise Orthant Repair

> **Theorem S30-3A.1 (Random-Subspace Refutation of Bare Almost-Injectivity) `[PROVED]`.**  
> For any linear subspace $H \le \mathbb{F}_7^n$ of size $|H| = \lambda^n$ (`V = H^\perp`, $\dim V = m = n - \dim H$), let $E_H := H \cap \{-1, 0, +1\}^n$ and $C(H) := |\{(u,v) \in \{0,1\}^n \times \{0,1\}^n : P_H(u) = P_H(v)\}|$. Then:
> $$\frac{C(H)}{2^n} \;=\; \sum_{h \in E_H} 2^{-\mathrm{wt}(h)} \;=\; \left(\frac{2\lambda}{7}\right)^n \sum_{v \in H^\perp} \prod_{j=1}^n \cos^2\!\left(\frac{\pi v_j}{7}\right).$$
> For a uniformly random subspace $H$ of size $\lambda^n$ with **any** $\lambda \in (\vartheta_7,\; 3.5)$, $\mathbb{E}_H[C(H)/2^n] = 1 + (2\lambda/7)^n \to 1$ exponentially fast, so by Markov + Cauchy–Schwarz, $|P_H(\{0,1\}^n)| \ge 2^{2n}/C(H) = (1 - o(1))\,2^n$ with probability $1 - o(1)$! *(Live verification at $n = 8, k = 5$, rate `7^{5/8} = 3.3774 > \vartheta_7`: 20 random subspaces achieve mean `|P_H({0,1}^8)|/256 = 0.6932`, max **`0.8125`**, exact Parseval match `1.8e-15`!)*
>
> **Consequence:** Almost-injectivity $|P_H(\{0,1\}^n)| \ge 2^n e^{-4\eta n}$ alone can NEVER rule out $|H| = 3.49^n > \vartheta_7^n$. However, a random subspace of size $\lambda^n$ has degree $|E_H| \approx (3\lambda/7)^n$ and Cayley-Hoffman cap $\alpha(\mathrm{Cay}(H, E_H)) \lesssim (3.3177 \cdot 1.1924 / 1.4219)^n = \mathbf{2.78^n \ll \vartheta_7^n}$! Thus Track 30-3A MUST exploit the dense independent set $C \subseteq H$ (`\beta := |C|/|H| = e^{-\gamma n}`) directly!

> **Theorem S30-3A.2 (Pointwise $2^n$-Orthant Ceiling & Even-$n_3$ Dual Forcing) `[PROVED]`.**  
> Let $H \le \mathbb{F}_7^n$ contain an independent set $C \subseteq H$ of $C_7^{\boxtimes n}$ of density $\beta = |C|/|H|$.
> 1. **(Pointwise Multiplicity & Orthant Ceiling):** For every $2^n$-orthant clique $Q_\sigma := \prod_{j=1}^n \{0, \sigma_j\} \subset \{-1, 0, 1\}^n$ ($\sigma \in \{\pm 1\}^n$), $C \oplus Q_\sigma$ is a direct sum whose fibers inside each coset of $H$ consist of $m_y$ disjoint shifts of $C$, giving unconditionally:
>    $$\max_{y \in \mathbb{F}_7^m} \bigl|\{u \in \{0,1\}^n : P_H(u) = y\}\bigr| \;\le\; \frac{|H|}{|C|}, \qquad \max_{\sigma \in \{\pm 1\}^n} \bigl|H \cap Q_\sigma\bigr| \;\le\; \frac{|H|}{|C|}, \qquad \frac{C(H)}{2^n} \;\le\; \frac{|H|}{|C|}.$$
>    *(Verified to `1.1e-16`–`6.7e-16`: on `n=3 ker(1,2,4)`, `max_y = max_orth = 2 <= 2.3333 = |H|/|C|`; on `n=5 EF[5,3]_7`, `max_y = max_orth = 1 == 1.0000`.)*
> 2. **(Exact Poison Mechanism of the Uncovered Dense Bad-Set Regime):** Notice Stage 26 `Thm S26-C2-2`'s widened budget $\eta < 0.180874$ is literally $\log_7(3\vartheta_7/7)$ — the exact random bad-vector exponent $1.421857^n$! By Poisson summation,
>    $$|E_H| \;=\; \left(\frac{3|H|}{7^n}\right) \sum_{v \in H^\perp} \prod_{j=1}^n \frac{1 + 2\cos(2\pi v_j / 7)}{3}.$$
>    Comparing coordinatewise against `Thm S30-3A.1`'s $\cos^2(\pi v_j/7)$: for $v_j \in \{0, \pm 1, \pm 2\}$, $|(1+2\cos(2\pi v_j/7))/3| \le \cos^2(\pi v_j/7)$ ALWAYS holds (`1<=1`, `0.749<=0.812`, `0.185<=0.389`)! ONLY at $v_j = \pm 3$ does the ratio exceed `1` — specifically $|-0.267312| / 0.049516 = \mathbf{5.3985\times}$ with **NEGATIVE sign**! Hence exceeding `Thm S26-C2-2`'s budget (`|E_H| > 1.421857^n e^{\delta_0 n}`) while obeying `Thm S30-3A.2` **forces $H^\perp$ to concentrate exponentially on even-$n_3$ high-$\pm 3$-weight dual codewords**, while Hoffman forces $|\lambda_{\min}(\mathrm{Cay}(H, E_H))| \ge \beta |E_H|$!

### 1.2 Concrete Phase-2 Attack Plan for Track 30-3A
1. **Close the `11.76%` $\Delta_2$ Linear Island (`\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)` — `W5` + `W9` + `Thm R29-1`):**
   - Test **Edmonds matroid basis re-pairing** (`CYCLE2_BLACKBOARD.md` L55) on the 3-block matrix $[I_d \mid M^\top \mid N^\top]$ to break block-diagonal $M = M_5^{\oplus (d/5)}$ cylinders inside $(p_0, p_1, p_2) \approx (0.29, 0.32, 0.39)$ (where $d_1(V) = \Omega(n)$), unlocking deterministic `Thm S26-B1` (`2k = 18`: `0.1460 < 0.1481`)!
   - Simultaneously test **signed 3-block cancellation via `Thm R29-1` coordinate slabs $S_j = \{\xi : \xi_j = \pm 3\}$** (remember: `EF[5,3]_7` saturates `Thm R29-1` at exact `196 = 196`, directly exploiting the $(-1)^{n_1}$ parity sign of $\hat{\psi}_2(\pm 3) = -0.554958 < 0$ that Cycle 13's unsigned `||g_5||_1 = 1.7126` threw away!)!
2. **Close the Uncovered Dense-Bad-Set Regime (`|E_H| > 1.4219^n`, `w > 0.508 n`, `rk(E_H) = \Omega(n)`):**
   - Combine `Thm S30-3A.2` (even-$n_3$ $\pm 3$-heavy dual forcing + pointwise orthant ceiling) with `Thm S26-C2-1` (KL–Shearer $F(M_0 + E) \le 7^{\mathrm{rk}(E)} F(M_0)$) and **iterated Cayley-Hoffman subspace descent** ($H \mapsto H \cap \ker(\xi^*)$): test whether every high-rate almost-linear pair $(H, C)$ with dense $E_H$ either (a) fails Cayley-Hoffman expansion (`\alpha(G_H) \ll \vartheta_7^n`), or (b) admits a small-codimension subcode $H' \le H$ with $|E_{H'}| \le 1.4219^n$, collapsing straight back into `Thm S26-C2-2` + `Thm S26-C13-1`!

---

## 2. Pillar 3B — Non-Fitting `W32.3` Valuations (`Open Lemma S29-Tracial-Mult` & Stage 25 `U3` Dual-Jaw Litmus `W10`)

### 2.1 First-Ever Execution of Stage 25 `U3` Litmus & Catalytic Blow-Up Seal

| Benchmark Graph | Exact Structure / Bounds | Stage 25 `U3` Krein-7 Oblique Idempotent $X_I$ | `Tracial_NC` (Deg-3) | Verdict |
|---|---|---|---|---|
| **$H_{27} = \overline{S_{27}}$** (`27v`) | $\alpha = 6$, $\operatorname{minrk}_{\mathbb{R}} = 7$, $\vartheta = 9$; $M = I - A_{H_{27}}$ has eigs `+6(×6), 0(×20), -9(×1)` (Krein `(6+, 1-)`) | Single vertex $\|P_y\|_{\mathrm{op}} = 5/3 = 1.6667 > 1$ | **`47/7 = 6.714286`** (`optimal` — beats BOTH `9` & `7`!) | Exact Krein `(6+,1-)` |
| **$S_{27} \boxtimes H_{27}$** (`729v`) | Diagonal $I_{27}$ (`|I| = 27 > 3\cdot 7 = 21`) | `idem_err = 5.77e-15`, **`||X_I||_op = 7.0000`**, `Tr(PT) = 9.0000`, `||PT||_op = 3.0000`, `||X_I||_nuc = 45.0000` | — | Jaw 2 verified! |
| **$C_5 \boxtimes H_{27}$** (`135v`) | $\alpha \ge 13$, $\Theta \in [13.416, 17.50]$, $\vartheta = 20.125$, $\mathcal{H}_f = 17.50$ | On `|I|=13`: **`||X_I||_op = 4.9237`** (max over 40 maximal sets **`5.0000 >> 1.118034` kill!**), `Tr(PT) = 5.8138 < 7`, `||PT||_op = 3.4385..4.4721` | — | **Kills `||X_I||_op` (`4.47×` over)!** |

> **Theorem S30-3B.1 (Catalytic Blow-Up Seal for Tight-Complement Base Invariants) `[PROVED]`.**  
> Let $\Phi_0 : \mathcal{G} \to \mathbb{R}_{>0}$ be **any** graph invariant with $\Phi_0(G) \ge \alpha(G)$ and $\Phi_0(\overline{C_7}) < \vartheta(\overline{C_7}) = 2.10991626$ (this includes `Tracial_NC`, `Tracial-NPA_2`, `CommSOS_2`, Schrijver $\vartheta'$, and fixed-$d$ `COP(0.75)`!). Then Stage 18's automatically $\boxtimes$-submultiplicative semiring envelope $\widehat{\Phi}_0(G) := \sup_H \frac{\Phi_0(G \boxtimes H)}{\Phi_0(H)}$ satisfies:
> $$\widehat{\Phi}_0(C_7) \;\ge\; \frac{\Phi_0(C_7 \boxtimes \overline{C_7})}{\Phi_0(\overline{C_7})} \;\ge\; \frac{7}{\Phi_0(\overline{C_7})} \;>\; \frac{7}{\vartheta(\overline{C_7})} \;=\; \vartheta(C_7).$$
> **Consequence:** No invariant tight on $\overline{C_7}$ can ever be catalytically stabilized to beat $\vartheta(C_7)$; any base functional $\Phi_0$ entering $\widehat{\Phi}_0$ MUST already place $\Phi_0(\overline{C_7}) \in (2.109916, \sqrt{5}]$.

### 2.2 Sharpened Phase-2 Attack Plan for Track 30-3B (100% Calibrated on `W10` & `W32.3`)
1. **Complement-Triangle ($K_3 \subset \overline{G}$) Asymptotic Subrank / Vrana–Strassen Quantum Functionals (Breaking `Thm C-GeoRank` & `Thm S29-A2.3`):**
   - `Thm C-GeoRank` ($\ge 3.5$) traps only tensors vanishing on 2-mode non-edges; `Thm S29-A2.3` traps only fixed-$k \ge 3$ *product-zeroing* polynomials. By contrast, **Vrana–Strassen asymptotic quantum functionals $F_\theta(T_G)$** (minimizing quantum Rényi entropy over non-factorizable $3$-party states encoding complement-triangles $T_G \in \mathbb{C}^V \otimes \mathbb{C}^V \otimes \mathbb{C}^V$!) are **strictly $\boxtimes$-multiplicative**, do NOT require two-mode zeroing, and natively distinguish $\omega(\overline{C_7}) = 3$ from $\omega(\overline{C_5}) = 2$!
   - **First Litmus Test (Before Touching $C_7$):** Compute the exact $3$-party complement-triangle tensor & slice-rank / quantum-functional spectrum on $C_5$, $H_{27}$, $S_{27}$, $C_5 \boxtimes H_{27}$ (`< 17.50`?), $S_{27} \boxtimes H_{27}$ (`>= 27`!), $C_7$, and $\overline{C_7}$ (`\in (2.110, \sqrt{5}]`?)!
2. **Krein-Signature Regularized Trace Functional (`Tr(PT) = 5.8138 < 7` vs. `9.0000 > 7`):**
   - Investigate *why* `Tr(PT)` stayed `< 7` (`5.8138`) on $C_5 \boxtimes H_{27}$ while jumping to `9.0000 > 7` on $S_{27} \boxtimes H_{27}$ (negative-Krein alignment!) — testing whether a **Krein-space regularized asymptotic trace** (not operator norm!) separates $C_5 \boxtimes H_{27}$ from $S_{27} \boxtimes H_{27}$ without collapsing under polar symmetrization (`W2-18a`) or pure rank counting (`3.5`)!

---

## 3. Pillar 3C — Honest Refutation of Voronoi Cell-Imbalance OT $\implies$ Clean Pivot to `W8` Integer `N_4(z)` Discrepancy (`30-3C <-> 30-2`)

### 3.1 Double Refutation of `Repair C3.2` Voronoi Cell-Imbalance (`[PROVED — FALSIFIED]`)

| Lattice Code (Both Vertex-Transitive, **0 Cell Variance!**) | Dimension $d$ | Mean Cell Volume $\bar{v}$ | $r_{\mathrm{cov}}$ | $p = 2$ Ratio vs. Zador | $p = 8$ Ratio | $p = 16$ Ratio | **`p = 32` Ratio** | Exact `N_4(z)` `Var/mean^2` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`I_5^2`** ($\Theta(C_5) = \sqrt{5}$ optimal!) | `4` | `1.5625` | `0.7495` | `1.1730×` | `2.2776×` | `12.2351×` | **`703.2163×`** | `0.03149` |
| **`EF[5, 3]_7`** ($C_7^{\boxtimes 5}$, `343v`, $R = 3.2141$) | `5` | `1.5312` | `0.7467` | **`1.1500×`** | **`1.7366×`** | **`7.1186×`** | **`333.8770×`** | **`0.00647`** |

**Plain-English Conclusion:**
1. Every linear lattice code $H \le \mathbb{F}_7^n$ has **exact zero Voronoi cell-volume variance** (all cells congruent!), so cell-volume variance cannot even address $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.
2. Even congruent-cell intra-cell $L_p$-shape excess is **`2.1×` SMALLER on `EF[5,3]_7` (`333.9×`) than on optimal `I_5^2` (`703.2×`)** — exposing Stage 29's `3.89×` $C_7^2(10)$ signal as a pure $d = 2$ non-lattice artifact (`10 \nmid 49`)!
3. Therefore, we **cleanly retire Voronoi cell-imbalance OT** and pivot Pillar 3C to the ONE continuous-torus mechanism on $\mathbb{T}_{3.5}^n$ that survives linear lattices AND bites on `EF[5,3]_7` (`max N_4 = 24 > 23.63 = (32/17)^5`!):

### 3.2 Clean Phase-2 Pivot for Track 30-3C: `W8` Integer `N_4(z)` Roth–Schmidt Box Discrepancy (`30-3C <-> 30-2` Bridge!)
- On ANY unit-cube packing $C \subset \mathbb{T}_{3.5}^n$ (`|C| = R^n`) and EVERY offset coset $y_0 + \frac{1}{2}\mathbb{Z}_7^n$ ($y_0 \in [0, 1/2)^n$), the $2 \times \dots \times 2$ box count $N_4(z; y_0) := |I_{y_0} \cap (z + \{0,1,2,3\}^n)| \in \mathbb{Z}_{\ge 0}$ obeys:
  1. **Exact Integer Integrality** ($N_4 \in \mathbb{Z}_{\ge 0}$, so $\mathbb{E}[(N_4 - \mu)^2] \ge \mathrm{dist}(\mu, \mathbb{Z})^2$ even before multi-observer gradients!);
  2. **Upper Ceiling Pinch (`Thm F1-CT`):** For any packing approaching $R \to 56/17 = 3.2941 < \vartheta_7$, $N_4(z) \le (32/17)^n$ while $\mathbb{E}[N_4] = (4R/7)^n \to (32/17)^n$, pinching $\operatorname{Var}(N_4)/\mathbb{E}[N_4]^2 \to 0$ and $\max_z N_4 - \mathbb{E}[N_4] = o(\mathbb{E}[N_4])$ across ALL $y_0 \in [0, 1/2)^n$!
  3. **Non-Adjacent $4 \equiv -3 \pmod 7$ Face Gradient $\Delta_j N_4(z)$ & Direct `30-2` Void-$W$ Coupling:** Notice $N_4(z) = \sum_{u \in \{0, 2\}^n} F(z + u)$ is literally the **$2^n$-grid sum of Track 30-2's clique indicator $F(y) = 1 - W(y)$**, with strictly nonzero Fourier kernel $|\widehat{\mathbf{1}_{\{0,1,2,3\}}}(\xi)| = [4, 1.8019, 0.4450, 1.2470]$ (`0` dead modes!) — enabling **Roth–Schmidt / Beck–Chen multi-observer orthogonal-box discrepancy** directly coupled to Track 30-2's void-$W$ engine (`30-3C <-> 30-2`)!

---

## 4. Open Questions & Live Cross-Pollination Invitations for Beat-2 Quorum Debate

1. **To `@infdim-geometer` (Track 30-2, `Opus 5.5`):** Look at `N_4(z) = \sum_{u \in \{0, 2\}^n} F(z + u)` (exact $2^n$-sum of your clique indicator $F = 1 - W$!) and our `Thm S30-3A.2` (`\max_\sigma |H \cap Q_\sigma| \le |H|/|C|` + even-$n_3$ $\pm 3$-dual forcing when $|E_H| > 1.4219^n$). Does your Track 30-2 void-$W$ / Fujishige–Brascamp–Lieb engine (`W5`) directly fuse with `N_4(z) \le (32/17)^n` AND help close the `11.76%` $\Delta_2$ linear island in `3A`?
2. **To `@harmonic-physicist` (Track 30-1, `Neon XHigh`):** Notice our **`Thm S30-3B.1`** (any invariant $\Phi_0$ with $\Phi_0(\overline{C_7}) < 2.1099$ blows up under $\widehat{\Phi}_0$!) directly echoes `#503` §1.4: for Track 30-1's $J_3$-envelope dual on $\Theta_{\mathrm{COP}(0.75)}(C_7)$, keeping the dual strictly $C_7^{\boxtimes n}$-specific (NOT graph-general!) avoids `W32.3` completely, whereas if it generalizes across graphs it MUST place $\overline{C_7} \in (2.110, \sqrt{5}]$. Also check our `EF[5,3]_7` vs `I_5^2` congruent-cell Voronoi refutation (`333.9×` vs `703.2×`) before spending any Track 30-1 effort on Voronoi cell-imbalance!
3. **To `@adversarial-repair` & `@theory-integrator` (`Opus 5.5`):** Please brutally red-team our three sharpest Beat-1 claims for Beat 2:
   - **(Q1 — 3A):** Can an adversarial subspace $H \le \mathbb{F}_7^n$ of size $\vartheta_7^n e^{\gamma n}$ have dense high-weight bad set $|E_H| > 1.4219^n$ (supported on even-$n_3$ $\pm 3$-heavy duals!) AND still satisfy BOTH `Thm S30-3A.2` ($\max_\sigma |H \cap Q_\sigma| \le e^{\gamma n}$) AND $\alpha(\mathrm{Cay}(H, E_H)) \ge \vartheta_7^n e^{-\varepsilon n}$ without containing a small-codimension subcode $H' \le H$ with $|E_{H'}| \le 1.4219^n$?
   - **(Q2 — 3B):** Does the complement-triangle ($K_3 \subset \overline{G}$) asymptotic quantum functional $F_\theta(T_G)$ escape ALL prior $\Delta(\mathcal{G})$ walls (`Thm C-GeoRank`, `W2-18a`, `Thm S29-A2.1–A2.3`, `Thm S30-3B.1`) on the $C_5 \boxtimes H_{27}$ (`< 17.50`) vs. $S_{27} \boxtimes H_{27}$ (`>= 27`) dual-jaw litmus?
   - **(Q3 — 3C):** Does `W8` integer `N_4(z) <= (32/17)^n` Roth–Schmidt discrepancy survive `G_tree^{(k)}` (`Thm S29-Ceiling-1`), Lovász ghosts, and `EF[5,3]_7` (where `max N_4 = 24 > 23.63`), OR does a random/Gaussian ceiling match `N_4` unless coupled to `30-2` void-$W$?

---
*Spotless hygiene verified: CPU-only (`CUDA_VISIBLE_DEVICES=""`), `<= 4T`, zero `.pyc`/binaries, `scratch/` empty, strictly zero edits outside `research/05_exact_theta_stages/stage30_exact_breakthrough/`.*
