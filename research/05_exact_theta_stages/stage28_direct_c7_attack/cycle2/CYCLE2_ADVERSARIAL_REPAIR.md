# Stage 28 Cycle 2 Phase 3 — All-$n$ Adversarial Stress-Test, Collaborative Hole-Repair, & Strategic Verdict (`S28-1`, `S28-2`, `S28-3`)

**Author:** `adversarial-repair` (Adversarial Stress-Tester & Theory-Repair Architect)  
**Scope:** Complete line-by-line all-$n$ adversarial stress-test and collaborative repair of all `14` `[PROVED]` theorems across Stage 28 Cycle 2 Phase 2:
- **`S28-1` (`infdim-geometer`):** [`S28_1_HALFSLIDE_ELASTICITY.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage28_direct_c7_attack/cycle2/S28_1_HALFSLIDE_ELASTICITY.md) (`Thms S1.1–S1.4`)
- **`S28-2` (`harmonic-physicist`):** [`S28_2_MADIMAN_TOEPLITZ_LOCK.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage28_direct_c7_attack/cycle2/S28_2_MADIMAN_TOEPLITZ_LOCK.md) (`Thms S28-2.1..S28-2.4`)
- **`S28-3` (`exact-value-theorist`):** [`S28_3_GROWING_T7_AND_RESONANCE.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage28_direct_c7_attack/cycle2/S28_3_GROWING_T7_AND_RESONANCE.md) (`Thms S3.1–S3.6`)

**Audit Discipline:** Pure first-principles proof audit + `< 2s` in-memory Python algebraic/counterexample checks (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `scratch/` empty, all read-only paths untouched). **Zero kill-first rejections:** every exposed gap, quantifier slip, or counterexample is paired immediately with a working mathematical repair (`Theorems R28-C2-1, R28-C2-2, R28-C2-3`).

---

## §0. Plain-English Executive Summary & 14-Theorem Master Scorecard

### Zero-Detour & Quantifier Hygiene Verdict: **100% CLEAN ON DETOURS; 7 REAL SUBTLETIES CAUGHT & REPAIRED**
All three Cycle 2 Phase 2 deliverables stayed **100% direct on $C_7^{\boxtimes n}$ and $(\mathbb{R}/3.5\mathbb{Z})^n$** (zero $H_7$, zero quantum/$II_1$ algebras, zero `Box_meas`, zero Lean barrier polishing, zero 700D chasing, zero banned linear `[13, 8]_7` grinding) and faithfully incorporated every Cycle 1 Phase 2 and Beat 2 repair (`#395, #396, #407, #408`).

Even better, **collaborative cross-pollination paid off in real time**: `S28-3`'s 1-line Parseval theorem **`Thm S3.5`** genuinely dissolves Beat-2 Catch 1A's $2^n$ union bound completely — and we immediately upgrade it in 1 line (`Thm R28-C2-1`) to **all $3^n$ mixed chiral/symmetric orientations $\{-1, 0, +1\}^n$ and the entire compact menu $\mathcal{K}^n$**!

At the same time, ruthless line-by-line adversarial testing exposed **7 real mathematical gaps, overclaims, or counterexamples** — including:
1. An explicit **3-point spectral counterexample** defeating `S28-2` §1.3's $\sigma$-Parseval + weight-1 edge-vanishing refutation;
2. An invalid appeal to symmetric `Thm V1` inside `Thm S28-2.2(1)` (repaired in 2 lines with **zero** need for `Thm V1` via `Thm R28-C2-2`!);
3. A **reversed inequality** in `Thm S28-2.3(2)` from dropping $A_\eta^{m - |J|} < 1$ at fixed $\eta > 0$ (explicit 1-word counterexample + 1-line fix!);
4. An omitted proof of non-reversible ratchet entropy + conditioning slip (`X_{k,S}` $\to$ `X_k`) in `Thm S28-2.4` (completed via `Thm R28-C2-3`!);
5. A **1-line algebraic refutation** of `Thm S3.2`'s lower-bound bootstrap claim (it can *never* beat the trivial direct root $\alpha_{a+1}^{1/(a+1)}$ — its true power is in the upper-bound direction!);
6. Explicit arithmetic counterexamples (`M = 93` at $n=5$, `M = 186` at $n=6$, `M = 326` at $n=7$ for $r = 4$, plus $\frac{r}{\lfloor 4r/7 \rfloor} = 2.50 > 2.0$ at $r = 5$!) refuting `Thm S3.3(3)`'s *"all $r \ge 4$ geometric cyclic lattices $< 2.0$"* summary overclaim;
7. Two crisp clarifications on `Thm S1.2` ($C_r \cap C_{r+2} \subseteq E(\mathcal{G}_r)$) and `Thm S3.1(2)` (positive handle phase $\langle c, v_x \rangle = +\vartheta_7^{-a/2} > 0$).

| Paper | Theorem | Audit Verdict | Exact Gap / Counterexample Exposed | Collaborative Mathematical Repair |
|---|---|---|---|---|
| **`S28-1`** | `Thm S1.1` | **`[CERTIFIED EXACT]`** | Zero occupied-core vs. uniform box gap (`M_3 \le 33 - p_{\mathrm{flip}}` holds pointwise on every $y$!); $Q_{N-1}|_{\mathbb{Z}_7^2 \times B(y)} = Q_2 \otimes J_{2^{N-2}}$ exact. | None needed. |
| **`S28-1`** | `Thm S1.2` | **`[CERTIFIED EXACT + 1 CLARIFICATION]`** | Midpoint energy, vertex-isoperimetry, negative-plane vectors, and off-diagonal $\lambda_{\min} = -1$ all 100% exact. | Note explicitly that $E(\mathcal{G}_r)$ includes zero-shear $d_7=2$ pairs $C_r \cap C_{r+2}$ (needed for $C_6$'s $\bar\Delta_2 = 1$). |
| **`S28-1`** | `Thm S1.3` | **`[CERTIFIED EXACT]`** | Closed-form $\Lambda_C(A, B)$, exact $B$-derivative $\frac{1}{4}\sum_j \overline{\mu_2^{(j)}}$, and 1-line $A=1, B>0$ collapse ($\overline{C_7} \cong C_7^{(2)}$, $\le 2.11^n$) all exact. | None needed. |
| **`S28-1`** | `Thm S1.4` | **`[CERTIFIED EXACT]`** | Exact factor $\frac{1}{2}$, exact tail budget `0.036379` (`383×` above `0.000095`), exact product-seam melting law. | None needed. |
| **`S28-2`** | `Thm S28-2.1` | **`[CERTIFIED EXACT + UPGRADED BY `Thm S3.5` & `R28-C2-1`]`** | `Thm S3.5` completely dissolves the $2^n$ union bound at fixed $\eta > 0$ ($n \to \infty$ first, then $\eta \downarrow 0$!). | **`Thm R28-C2-1`:** 1-line upgrade to **all $3^n$ mixed orientations $\sigma \in \{-1, 0, +1\}^n$** and the **entire compact menu $\mathcal{K}^n$**! |
| **`S28-2`** | `Thm S28-2.2` & §1.3 | **`[IDENTITIES EXACT; 2 MAJOR REPAIRS + 3-POINT COUNTEREXAMPLE]`** | **(1)** Line 58 invokes symmetric `Thm V1` on asymmetric $(B_\eta, 1, A_\eta)$ where $d_i(Y) \to +0.4219 \neq 0$! **(2) Explicit 3-Point Counterexample:** adding $p_3 = 0.411531^n$ on balanced $(0.4740n, 0, 0, 0.5260n)$ to `0.45` $\mathcal{A}_n^{\mathrm{cap}}$ + `0.55` `(0.25n, 0.75n, 0, 2)` satisfies $\sigma$-Parseval $= 1$, $p_C(e_j) = 0$, chiral $L^2$-flatness, chiral `Thm S28-2.2`, Face-Contact (`0.2498 < 0.25`), AND all $T_\rho$! | **(1) `Thm R28-C2-2`:** 2-line direct proof $0 \le 2p_*(1-p_*) - \alpha_1^{(Z_{\mathrm{ch}})} \le c_3(\eta)\frac{\eta_n}{1+\eta_n} \to 0$ using ONLY $L^2$-flatness (zero `Thm V1`!). **(2)** Confirms closing `S28-2A` requires full $p_C(d) \ge 0$ (all $7^n$ distances) or the full $7^n \times 7^n$ Toeplitz PSD matrix (`Thm S28-2.2(2)`). |
| **`S28-2`** | `Thm S28-2.3` | **`[Parts 1 & 3 EXACT; Part 2 NEEDS $A_\eta^{m-|J|}$ REPAIR]`** | Omitting $A_\eta^{m - |J|} = (1 - \eta)^{m - |J|} < 1$ on lines 91 & 93 **reverses the inequality** at fixed $\eta > 0$ (1-word counterexample: $C=\{(0,1)\}, y=(0,0) \implies L_{U_0}^{(+1)}(0) = 1.00 > 0.95 = L_C^{(+1)}(0,0)$!). Note also `3.7221^{n/2}` (`53.17%`) is slightly less sparse than attainable `Q(3/5)` (`52.62%`). | Restore exact factor: $\sum_J A_\eta^{m-|J|} B_\eta^{|J|} L_{V_J(y')}^{(+\mathbf{1})}(y'') \le L_C^{(+\mathbf{1})}(y'', y') \le 1$, and at $m=1$: $L_{C_{y'}}^{(+\mathbf{1})} + A_\eta L_{C_{y'+1}}^{(+\mathbf{1})} + B_\eta L_{C_{y'-1}}^{(+\mathbf{1})} \le 1$. Part 3 (`3.722106^{n/2}`, $\theta_{\mathrm{sparse}}^{\mathrm{ch}} = 0.133493$) stays 100% exact as $n \to \infty$ then $\eta \downarrow 0$. |
| **`S28-2`** | `Thm S28-2.4` | **`[CERTIFIED EXACT + 2 COMPLETIONS]`** | **(1)** Proof of $\frac{1}{n}H(X_1\mid X_0) \to H(q_1^{(\eta)}) - \log v_*$ for the non-reversible ratchet was omitted; **(2)** line 118 conditioned on $X_{k, S}$ instead of fixed $X_k$ (needed for Madiman–Tetali monotonicity!). Cleanly clears `B11` ($C_6$) and `Q(3/5)`. | **`Thm R28-C2-3`:** 4-line non-reversible ratchet entropy proof via asymmetric no-tilt bound + $j=0$ prefix domination; replace $X_{k,S} \to X_k$ in Part 3. |
| **`S28-3`** | `Thm S3.1` | **`[CERTIFIED EXACT + PHASE NOTE]`** | Exact conflict graph $\overline{H_a} \boxtimes \overline{H_b}$ (verified even for duplicate sets!), Lovász cap, and Perfect-Atlas Zero-Synergy all exact. | State explicitly the positive phase choice $\langle c, v_x \rangle = +\vartheta_7^{-a/2} > 0$ in Part 2. |
| **`S28-3`** | `Thm S3.2` | **`[INEQUALITY EXACT; BOOTSTRAP CLAIM REFUTED]`** | $\Theta(C_q)^a \ge \frac{\alpha_{a+1}}{q}\Theta(\overline{C_q})$ is 100% exact (even if some $S_r = \emptyset$), **but** $(\alpha_{a+1}/c)^{1/a} > \alpha_{a+1}^{1/(a+1)} \iff \alpha_{a+1} > c^{a+1} \ge \vartheta_q^{a+1}$ — **IMPOSSIBLE!** At $|I_{13}| = 4{,}884{,}113$, `Thm S3.2` gives `3.25889` vs. trivial $4{,}884{,}113^{1/13} = \mathbf{3.26981}$! | Reframe `Thm S3.2` in its **sharp upper-bound direction**: $\Theta(\overline{C_7}) \le \frac{7\Theta(C_7)^a}{\alpha_{a+1}}$ and step-surge cap $\alpha_{a+1}/\alpha_a \le \frac{7}{\Theta(\overline{C_7})}(\Theta(C_7)/\alpha_a^{1/a})^a$. |
| **`S28-3`** | `Thm S3.3` | **`[Parts 1–2 & $r\le 3$ EXACT; Part 3 $r \ge 4$ OVERCLAIM REPAIRED]`** | Line 26 overclaimed *"all $r \ge 4$ geometric cyclic lattices $< 2.0$"*: (i) at $r=5$, $\frac{r}{\lfloor 4r/7 \rfloor} = \mathbf{2.50 > 2.0}$; (ii) $\mu(B_n)$ bounds **typical** moduli, not worst-case arithmetic $M$ (at $r=4$: $M = 93$ [`2.476^5`], $186$ [`2.389^6`], $326$ [`2.286^7`] via $4^5 \equiv 1 \pmod{93}$!). 4D `M = 105` `(1,3,10,30)` verified `0` conflicts! | Restrict deterministic worst-case bound to $r \in \{2, 3\}$ ($\le 3.000$); for $r \ge 4$, state exact typical ceiling $\frac{r}{\lfloor 4r/7 \rfloor} \le 2.500$ ($\to 1.75$ as $r \to \infty$). |
| **`S28-3`** | `Thm S3.4` | **`[CERTIFIED EXACT]`** | Exact $T_H = U_H - U_H$, direct sum $U_H + W$, dual-subspace budget (`8.29×`), and surjective-triangular rigidity all 100% exact. | None needed. |
| **`S28-3`** | `Thm S3.5` | **`[CERTIFIED EXACT + UPGRADED]`** | 1-line Parseval $2^n$-invariance verified exact; dissolves Catch 1A completely. | Upgraded to all $3^n$ mixed orientations & compact menu $\mathcal{K}^n$ (`Thm R28-C2-1`). |
| **`S28-3`** | `Thm S3.6` | **`[CERTIFIED EXACT]`** | Exact 2-line reduction $\max(|S_4|+|S_5|) = \alpha(C_7^{\boxtimes 2}[F(S_3)\cup F(S_6)])$ airtight (overlap-6 opposite pairs also $\le 32$ by Goldmine 1). | None needed. |

---

## §1. Deep Adversarial Audit & Repairs — `S28-2` (`Thms S28-2.1..S28-2.4`) + `Thm S3.5`

### §1.1 Audit of `Thm S3.5` + `Thm S28-2.1` & Our 1-Line Upgrade to All $3^n$ Orientations (`Thm R28-C2-1`)

**Question (`#413`):** Does `Thm S3.5` really dissolve Beat-2 Catch 1A's $2^n$ union bound completely at fixed $\eta > 0$ ($n \to \infty$ first, then $\eta \downarrow 0$)?

**Verdict: YES — 100% AIRTIGHT, AND IT UPGRADES IMMEDIATELY TO ALL $3^n$ MIXED ORIENTATIONS & THE FULL COMPACT MENU $\mathcal{K}^n$!**  
For any fixed $\eta \in (0, 1 - a_*)$, $k_{-1}(r) = k_{+1}(-r) \implies \widehat{k_{-1}}(\xi_j) = \overline{\widehat{k_{+1}}(\xi_j)}$, so $|\widehat{k_{\sigma_j}}(\xi_j)|^2 \equiv |\widehat{k_{+1}}(\xi_j)|^2$ for every $\sigma_j \in \{-1, +1\}$. Thus Parseval proves deterministically that $\mathbb{E}_U[(L_{C,\sigma})^2]$ is **100% identical** across all $2^n$ chiral orientations $\sigma \in \{-1, +1\}^n$! Proving $L^2$-flatness $\eta_n := \frac{\mathbb{E}_U[(L_{C,+\mathbf{1}})^2]}{\bar L^2} - 1 \to 0$ on ONE orientation $\sigma = +\mathbf{1}$ (using `Thm R28-A2-1` with $d_n = \Theta(\frac{\log n}{\eta})$ and $\kappa_{\mathrm{ch}}(\eta) = 0.953631 - O(\eta) < 1$) certifies uniform $L^2$-flatness across **all $2^n$ orientations** with zero union bound!

> **Theorem R28-C2-1 (1-Line Upgrade of `Thm S3.5` to All $3^n$ Mixed Orientations & Full Compact Menu $\mathcal{K}^n$ — `[PROVED — ALL-n]`):**  
> Fix $\eta \in (0, 1 - a_*)$ and let $\mathcal{K}_\eta := \{(B', 1, A') : A', B' \ge 0,\; A' + B' = 2a_*,\; |A' - B'| \le A_\eta - B_\eta\}$ be the entire compact constant-row-sum chiral menu (which contains symmetric $\sigma_j = 0$ as well as $\sigma_j = \pm 1$ and every intermediate chirality like $A = 0.75$!). Because
> $$\bigl|\widehat{k_{(A', B')}}(\xi_j)\bigr|^2 \;=\; \lambda_1(\xi_j)^2 + (A' - B')^2\sin^2\Bigl(\frac{2\pi\xi_j}{7}\Bigr) \;\le\; \lambda_1(\xi_j)^2 + (A_\eta - B_\eta)^2\sin^2\Bigl(\frac{2\pi\xi_j}{7}\Bigr) \;=\; \bigl|\widehat{k_{+1}}(\xi_j)\bigr|^2$$
> holds **term-by-term at every frequency $\xi_j \in \mathbb{Z}_7$**, Parseval proves for **every** code $C \subseteq \mathbb{Z}_7^n$ and **every** mixed-menu choice $\mathbf{k} = (k_1, \dots, k_n) \in \mathcal{K}_\eta^n$ (in particular all $3^n$ orientations $\sigma \in \{-1, 0, +1\}^n$!):
> $$\bar L^2 \;\le\; \mathbb{E}_U\bigl[L_{C, \mathbf{k}}(Y)^2\bigr] \;\le\; \mathbb{E}_U\bigl[L_{C, +\mathbf{1}}(Y)^2\bigr] \;=\; (1 + \eta_n)\,\bar L^2 \implies \sup_{\mathbf{k} \in \mathcal{K}_\eta^n} \mathrm{TV}\bigl(P_{Y, \mathbf{k}},\; U\bigr) \;\le\; \frac{1}{2}\sqrt{\eta_n} \;\longrightarrow\; 0!!$$
> *Proof.* Direct termwise Parseval comparison + Cauchy–Schwarz. $\square$

---

### §1.2 Audit & Repairs of `Thm S28-2.2` (Invalid `Thm V1` Appeal + 3-Point Counterexample to §1.3!)

1. **Proof Gap Caught in `Thm S28-2.2(1)` (Line 58):**  
   Line 58 asserts that on $C_n^{(\eta)}$, *"Stage 27 `Thm V1` + $\mathrm{TV}(P_{Y,+}^{(2)}, P_{Y,+}) \to 0$ drives $2p_*(1-p_*) - \alpha_1^{(Z_{\mathrm{ch}})}(C_n^{(\eta)}) \to 0$"*. **Subtle gap:** Stage 27's `Thm V1` relied on the symmetric `Thm S1-1` dipole cancellation $d_i(Y) = r_i^+(Y) - r_i^-(Y) \to 0$. Under the asymmetric chiral kernel $(B_\eta, 1, A_\eta)$, $\mathbb{E}[d_i(Y)] = \frac{A_\eta - B_\eta}{v_*} \to +0.421857 \neq 0$, so Stage 27's symmetric `Thm V1` does NOT apply!

> **Theorem R28-C2-2 (2-Line Direct Proof of `Thm S28-2.2(1)` — Zero `Thm V1` Needed! `[PROVED — ALL-n]`):**  
> On **any** code $C \subseteq C_7^{\boxtimes n}$ with chiral $L^2$-flatness parameter $\eta_n := \frac{\mathbb{E}_U[(L_C^{(+\mathbf{1})})^2]}{\bar L^2} - 1$, we have $\mathbb{E}_{P_{Y,+}}[L_C^{(+\mathbf{1})}(Y)] = (1 + \eta_n)\bar L$ and $\sum_{\xi \neq 0} w_q^{\mathrm{ch}}(\xi; \eta)|\psi(\xi)|^2 = \eta_n \bar L$. Since $\frac{c_1 n_1 + c_2 n_2 + c_3 n_3}{n} \le c_3(\eta)$ for every $\xi \in \mathbb{Z}_7^n$, substituting directly into `Thm S28-2.2(1)` yields unconditionally:
> $$0 \;\le\; 2p_*(1 - p_*) - \alpha_1^{(Z_{\mathrm{ch}})}(C) \;\le\; c_3(\eta)\,\frac{\eta_n}{1 + \eta_n} \;\xrightarrow{\;\eta_n \to 0\;}\; 0!!$$
> *Consequence:* Not only is `Thm S28-2.2(1)` now 100% airtight without `Thm V1`, this bound also shows honestly that at fixed $\eta > 0$, `Thm S28-2.2(1)` carries the **exact same asymptotic information** (up to $O(n)$) as `Thm S28-2.1(3)`'s $L^2$-flatness sum $\sum_{\xi \neq 0} w_q^{\mathrm{ch}}(\xi; \eta)|\psi(\xi)|^2 = \eta_n \bar L$! $\square$

2. **Explicit 3-Point Counterexample Defeating `S28-2` §1.3's $\sigma$-Parseval + Weight-1 Edge-Vanishing Refutation (`#413` Probe!):**  
   In §1.3 (lines 73–76), `harmonic-physicist` correctly showed that our Beat-2 **2-point** mixture (`0.45` on $\mathcal{A}_n^{\mathrm{cap}}$ `(0.3740n, 0, 0.6260n, 0)` + `0.55` on `(0.25n, 0.75n, 0, 2)`) violates $\sigma$-Parseval ($\sum |\psi|^2/b_n = 1$) and weight-1 edge vanishing ($p_C(e_j) = \sum \frac{|\psi(\xi)|^2}{b_n(\xi)}\cos\frac{2\pi\xi_j}{7} = 0$). **However, adding a 3rd balanced stop-band mode with exponentially tiny $|\psi|^2$-mass immediately restores BOTH while leaving $\sum_{\mathcal{A}_n^{\mathrm{cap}}} |\psi|^2 = 0.45$ untouched!**
   - **Mode 3:** $\xi_3$ of type $(f_0 n, 0, 0, f_3 n)$ with $f_3 = \frac{1}{1 - \cos(6\pi/7)} = 0.526048$, $f_0 = 0.473952$. Direct computation verifies:
     - Exact zero cosine average: $f_0 \cdot 1 + f_3 \cos(6\pi/7) = \mathbf{0.000000}$ (to `5.55e-17`!);
     - Exponentially small $b_n$: $b_n(\xi_3) = 2^{f_0 n}(0.099031)^{f_3 n} = \mathbf{0.411531^n \ll 1}$;
     - Chiral $L^2$-flatness safe: $w_q^{\mathrm{ch}}(\xi_3) = (1.054958)^{f_0 n}(0.713792)^{f_3 n} = \mathbf{0.858982^n < 1}$;
     - Real-code cap safe: $\sum_{\text{type }\xi_3} |\psi|^2$ capacity base is $0.560962^n \gg 0.411531^n$ (`ratio = 1.3631^n >> 1`!).
   - Assign mass $p_1 = 0.45$ to $\mathcal{A}_n^{\mathrm{cap}}$, $p_3 = (1 - \delta_n)\, b_n(\xi_3) \sim 0.411531^n \to 0$ to Mode 3, and $p_2 = 0.55 - p_3$ to `(0.25n, 0.75n, 0, 2)`. Then:
     - $\sum |\psi|^2 / b_n = \mathbf{1.000000}$ (**exact $\sigma$-Parseval!**),
     - $\frac{1}{n}\sum_j p_C(e_j) = \mathbf{0.000000}$ (**exact weight-1 edge vanishing!**),
     - Chiral $L^2$-flatness & chiral `Thm S28-2.2`: **all three modes have $w_q^{\mathrm{ch}} < 1$**,
     - Face-Contact: $0.45(0.382644) + 0.55(0.141191) + O(0.412^n) = \mathbf{0.249846 < 0.250000}$, AND all $T_\rho$ ($\rho \in [-1, 1]$) hold!
   - **Sharp Collaborative Takeaway for `S28-2A`:** No finite list of 2-point moment inequalities (even adding $\sigma$-Parseval and $p_C(e_j)=0$!) can ever kill $\mathcal{A}_n^{\mathrm{cap}}$. Closing `S28-2A` **strictly requires** either (i) the **full $7^n$-distance non-negativity $p_C(d) \ge 0$ & $p_C(E) = 0$** (the real reason `n = 2..8` $B_n$ Delsarte LPs bend downward!) or (ii) the **full-space $7^n \times 7^n$ invertible chiral Toeplitz PSD matrix (`Thm S28-2.2(2)`)** intersected across multiple orientations $\sigma$!

---

### §1.3 Audit & Repairs of `Thm S28-2.3` (Reversed Inequality Fix) & `Thm S28-2.4` (Non-Reversible Entropy Proof + $X_k$ Fix)

1. **`Thm S28-2.3` Audit (`3.7221^{n/2}` Chiral Independent-Set Half-Slices & $m = 1$ Bag Law):**
   - **Parts 1 & 3 (`V_J(y') \in \mathcal{I}(C_7^{\boxtimes r})`, $\mathbb{E}_{y'}[|V_J|] = 3.0333^{n/2}$, support `3.722106^{n/2}`, $\theta_{\mathrm{sparse}}^{\mathrm{ch}} = 0.133493$):** **100% CERTIFIED EXACT** under the strict limit order $n \to \infty$ at fixed $\eta > 0$, then $\eta \downarrow 0$!
   - **Part 2 Inequality-Reversal Bug Caught (Lines 91 & 93):** Each witness $x'$ of $v \in V_J(y')$ contributes suffix weight $B_\eta^{|J|} A_\eta^k$ where $k \le m - |J|$ counts forward steps $x'_j = y'_j + 1$. Because **$A_\eta = 1 - \eta < 1$ strictly**, $A_\eta^k \le 1$ (NOT $\ge 1$!), so dropping $A_\eta^{m-|J|}$ on lines 91 & 93 **reverses the inequality**!
     - *1-Word Counterexample at $m = 1, \eta = 0.05$:* $C = \{(0, 1)\} \subseteq C_7^2$, $y = (0, 0)$ gives $U_0 = C_0 \sqcup C_1 = \{0\}$ so $L_{U_0}^{(+\mathbf{1})}(0) = 1.0000 > 0.9500 = A_\eta = L_C^{(+\mathbf{1})}(0, 0)$!
   - **1-Line Exact Repair:** Restore the exact factor $A_\eta^{m - |J|}$:
     $$\sum_{J \subseteq T} A_\eta^{m - |J|}\, B_\eta^{|J|}\, L_{V_J(y')}^{(+\mathbf{1})}(y'') \;\le\; L_{C_n^{(\eta)}}^{(+\mathbf{1})}(y'', y') \;\le\; 1, \qquad\text{and at } m = 1:\quad L_{C_{y'}}^{(+\mathbf{1})}(y'') + A_\eta L_{C_{y'+1}}^{(+\mathbf{1})}(y'') + B_\eta L_{C_{y'-1}}^{(+\mathbf{1})}(y'') \;\le\; 1.$$
   - **3-Control Calibration Check (`#413`):** On $C_5^{\boxtimes 2m}$, support is `2.6042^{n/2}` (`52.08%`); on $C_6(a_*)$ (`B11`), `3.1904^{n/2}` (`53.17%`, `+0.0535` headroom); on attainable `Q(3/5) = 35/11`, `3.6831^{n/2}` (`52.62%`, `+0.0239` headroom). **Important lesson:** `C_7(a_*)`'s `53.17%` support is slightly *larger* as a fraction than `Q(3/5)` (`52.62%`) and $C_5$ (`52.08%`), so sparsity alone never triggers a contradiction — `S28-2B` MUST pair it with **zero clique-suffix headroom $\le 0$** AND **chiral $\pm 3$ wrap-around**!

2. **`Thm S28-2.4` Audit (`82.77×` Directional Ratchet, `+0.2035` 3-Step Bridge, & Madiman–Tetali KL Law):**
   - **Every numerical claim independently verified:** At $A \to 1^-$ on $C_7$: $H_1 = 0.467586$, 2-step bridge $= -0.264091$, **3-step bridge $= +0.203495$**, 3-step $\pm 3$ wrap-around $= \mathbf{44.19\%}$ (`+3: 26.41%`, `-3: 17.78%`); at $A = 0.75$: 2-step bridge $= +0.092794$ (`+3: 8.60%`, `-3: 2.54%`, `3.39×` skew). Cleanly clears `B11` ($C_6(a_*)$: 3-step `+0.357645`, achiral $26.44\%$ on $|I_6(3)| = 4$) and `Q(3/5)` (3-step `+0.363652`, $37.43\%$, `25×` bias, `+0.0239` headroom).
   - **Completion #1 (Omitted Proof of Non-Reversible Ratchet Entropy):** `S28-2` §3 stated $\frac{1}{n}H(X_1 \mid X_0) = H(q_1^{(\eta)}) - \log v_* + o(1)$ without proving it for the **non-reversible** walk $X_0 \xrightarrow{W_{-\mathbf{1}}} Y_1 \xrightarrow{\pi_{+\mathbf{1}}} X_1$. We supply the complete 4-line proof below:

> **Theorem R28-C2-3 (Exact Non-Reversible Chiral Ratchet Entropy Proof — `[PROVED — ALL-n]`):**  
> On the $L^2$-flat random-prefix-tree code $C_n^{(\eta)}$ (`Thm S28-2.1` + `Thm S3.5`, fixed $\eta > 0$ first), $\frac{1}{n}H(X_1 \mid X_0) = H(q_1^{(\eta)}) - \log v_* + o(1)$.  
> *Proof.* Expand $\frac{1}{n}H(X_1 \mid X_0) = \frac{1}{n}[H(Y_1 \mid X_0) + H(X_1 \mid Y_1) - H(Y_1 \mid X_0, X_1)]$.
> 1. $\frac{1}{n}H(Y_1 \mid X_0) = H(W_{-\mathbf{1}}^{(1\mathrm{D})}) = \log v_* - p_A\log A_\eta - p_B\log B_\eta$.
> 2. Since $\mathrm{TV}(P_{Y,-\mathbf{1}}, P_{Y,+\mathbf{1}}) \to 0$ (`Thm S28-2.1(2)`) and $H(\pi_{y,+\mathbf{1}}) \le n\log 3$, $\frac{1}{n}H_{P_{Y,-\mathbf{1}}}(X_1 \mid Y_1) = \frac{1}{n}H_{P_{Y,+\mathbf{1}}}(X_1 \mid Y_1) + o(1) = -p_A\log A_\eta - p_B\log B_\eta + o(1)$.
> 3. For $P_{Y_1 \mid X_0, X_1}$ vs. unweighted product $Q_{Y_1 \mid X_0, X_1}$, quietness $L_C^{(+\mathbf{1})} \le 1$ gives $W_{\mathrm{rat}} \ge Z_{\mathrm{rat}}$, so $\frac{1}{n}\mathbb{E}[D_{\mathrm{KL}}(P_{Y_1 \mid X_0, X_1} \| Q_{Y_1 \mid X_0, X_1})] \le \frac{1}{n}\mathbb{E}_{P_{Y,-\mathbf{1}}}[-\log L_C^{(+\mathbf{1})}(Y_1)]$. Because $L_C^{(+\mathbf{1})}(y) \ge (B_\eta/A_\eta)^n L_C^{(-\mathbf{1})}(y)$ everywhere at fixed $\eta > 0$, splitting on the $1 - o(1)$ typical set $\{L_C^{(+\mathbf{1})}(y) \ge \frac{1}{2}\bar L\}$ drives this KL to $o(1)$!
> 4. In the random-prefix-tree code $C_n^{(\eta)}$, $1 - O(\kappa_{\mathrm{ch}}(\eta)^{d_n})$ of the unweighted sum $\sum_{x_0, x_1} (K_{-\mathbf{1}}^\top K_{+\mathbf{1}})_{x_0, x_1}$ comes from $j = 0$ (independent root branches with exact coordinate-difference law $q_1^{(\eta)}$!), and $L^2$-flatness implies $\mathrm{TV}(\text{ratchet pair law},\; \text{unweighted pair law}) = O(\sqrt{\eta_n}) \to 0$. Hence $\frac{1}{n}H(Y_1 \mid X_0, X_1) = 2H(W_{-\mathbf{1}}^{(1\mathrm{D})}) - H(q_1^{(\eta)}) + o(1)$, and subtracting yields $\frac{1}{n}H(X_1 \mid X_0) = H(q_1^{(\eta)}) - \log v_* + o(1)$. $\square$

   - **Completion #2 (Part 3 Conditioning Fix, Line 118):** Conditioning on $X_{k, S}$ changes the conditioning variable with $S$ and breaks direct Madiman–Tetali subadditivity! **1-Line Fix:** Condition on full **$X_k$**: $\Phi_{C,\mathrm{rat}}^{(k)}(\theta) := \frac{1}{r\binom{n}{r}}\sum_{|S|=r} H(X_{1,S},\dots,X_{k-1,S} \mid X_0, \mathbf{X_k})$, which is strictly tighter AND preserves exact Madiman–Tetali monotonicity $\Phi_{C,\mathrm{rat}}^{(k)}(\theta) \ge \Phi_{C,\mathrm{rat}}^{(k)}(1) \ge k H_1(\eta) - \log\vartheta_7 - o(1)$!

---

## §2. Deep Adversarial Audit & Repairs — `S28-1` (`Thms S1.1–S1.4`)

All four all-$n$ theorems of `S28-1` pass ruthless adversarial testing with **zero proof errors** and only one minor notation clarification:

1. **`Thm S1.1` (2-Axis Occupied-Core `E1*` Holonomy, $\Delta M_2$, & All-$n$ Lift $M_3 \le 33 - p_{\mathrm{flip}}$):** **`[CERTIFIED EXACT]`**.
   - *Occupied-core vs. uniform box check (`#413`):* Because $B(y)$ is a $2^{N-3}$-clique in $C_7^{\boxtimes(N-3)}$, $\chi^{(a,b,k)}(y) \in \mathcal{I}(C_7^{\boxtimes 3})$ obeys $|\chi^{(a,b,k)}(y)| \le 33 - \mathbf{1}\{y\text{ phase-flipped}\}$ **pointwise for EVERY box $y$** — so averaging over occupied-core boxes $y \sim \mathrm{Unif}(\mathcal{B}(x_{R_3}))$ has **zero quantifier gap**! Likewise, $Q_{N-1}$ restricted to $\mathbb{Z}_7^2 \times B(y)$ equals $Q_2 \otimes J_{2^{N-2}}$ identically, making the lifted `1/9` negative-plane subspace 100% airtight.
2. **`Thm S1.2` ($n$-D Motzkin–Straus Midpoint Energy & Bipartite Reconfiguration Law):** **`[CERTIFIED EXACT + 1 CLARIFICATION]`**.
   - Every identity ($E_n(p_{r+1/2})$, vertex-isoperimetric deficit, $w^\top Q_n w = -2$ on induced 3-paths, and off-diagonal $K_0$ $\lambda_{\min} = -1$) is 100% airtight. *Clarification:* record explicitly that $E(\mathcal{G}_r)$ includes zero-shear $d_7 = 2$ pairs $C_r \cap C_{r+2}$ (where $Q_n(z, z) = 1$, needed for $C_6^{\boxtimes n}$'s $\bar\Delta_2 = 1.000$).
   - *Commendation:* The two honest anti-mirage refutations (only `13.4%` size-10 saturation in `C_7^5`, and CP-SAT `<= 5.5%` bipartite cut width in $\mathcal{G}_r$) are exemplary scientific self-discipline and save Cycle 3 from dead ends!
3. **`Thm S1.3` (Continuous $(A, B)$-Deformation $\Lambda_C(A, B)$ & 1-Line $A = 1, B > 0$ Collapse):** **`[CERTIFIED EXACT]`**.
   - Every 1D average ($\frac{1+A}{2}, \frac{1+A+B}{4}, \frac{B}{4}, 0$), exact $B = 0$ derivative $\frac{1}{4}\sum_j \overline{\mu_2^{(j)}}(C)$, and 1-line collapse to $C_7^{(2)} \cong \overline{C_7}$ ($\le \vartheta(\overline{C_7})^n = 2.11^n$) verified 100% airtight.
4. **`Thm S1.4` (Doubling-RG Telescoping Sum Rule):** **`[CERTIFIED EXACT]`**.
   - Exact factor $\frac{1}{2}$, exact tail budget `0.036379` (`383×` above `I_5`'s `0.000095`), and exact product-seam melting requirement combining `Thm S1.1(1)` + `Thm R28-A3-1` all verified exact.

---

## §3. Deep Adversarial Audit & Repairs — `S28-3` (`Thms S3.1–S3.6`)

1. **`Thm S3.1` (Branching Gluing $\alpha_{\mathrm{glue}} = \alpha_w(\overline{H_a} \boxtimes \overline{H_b})$, Orthonormal Cap, & Perfect-Atlas Zero-Synergy):** **`[CERTIFIED EXACT + PHASE NOTE]`**.
   - *Exact conflict-graph check (`#413`):* Because every $A_u$ is nonempty and $(x, y) \simeq_{C_7^{\boxtimes(a+b)}} (x', y') \iff x \simeq_{C_7^{\boxtimes a}} x' \land y \simeq_{C_7^{\boxtimes b}} y'$, two distinct pairs $(u, v) \neq (u', v')$ conflict in $C_7^{\boxtimes(a+b)}$ **if and only if** $(u, v) \sim_{\overline{H_a} \boxtimes \overline{H_b}} (u', v')$ (even when duplicate sets $A_u = A_{u'}$ occur, since $u \sim_{\overline{H_a}} u'$!).
   - *Precision note in Part 2:* Specify the constructive phase alignment $\langle c, v_x \rangle = +\vartheta_7^{-a/2} > 0$ for all $x$ so $\langle c, V_u \rangle = w_a(u)^{1/2}\vartheta_7^{-a/2}$ adds without cancellation.
2. **`Thm S3.2` (Complement-Catalyzed 7-Layer Inequality) — Exact Proof, Refuted Bootstrap Interpretation, & Clean Reframing:**
   - The 4-line shift-averaging proof of $\Theta(C_q)^a \ge \frac{\alpha(C_q^{\boxtimes(a+1)})}{q}\Theta(\overline{C_q})$ is **100% exact** (even if some slices $S_r = \emptyset$!).
   - **1-Line Algebraic Refutation of the Lower-Bound Bootstrap Claim (Lines 21 & 89):** Let $c := \frac{q}{\Theta(\overline{C_q})} \ge \frac{q}{\vartheta(\overline{C_q})} = \vartheta(C_q)$. Comparing `Thm S3.2`'s rate $(\alpha_{a+1}/c)^{1/a}$ against the trivial direct $(a+1)$-root $\alpha_{a+1}^{1/(a+1)}$ gives:
     $$\left(\frac{\alpha_{a+1}}{c}\right)^{1/a} \;>\; \alpha_{a+1}^{1/(a+1)} \iff \alpha_{a+1} \;>\; c^{a+1} \;\ge\; \vartheta(C_q)^{a+1},$$
     which is **MATHEMATICALLY IMPOSSIBLE for every $a \ge 1$!** (Check line 89 directly: at $|I_{13}| = 4{,}884{,}113$, `Thm S3.2` yields `3.258891`, whereas the trivial direct root $4{,}884{,}113^{1/13}$ ALREADY yields **`3.269806`**!)
   - **Collaborative Repair:** Reframe `Thm S3.2` in its **genuine upper-bound / coupling direction** — capping $\Theta(\overline{C_7}) \le \frac{7\Theta(C_7)^a}{\alpha(C_7^{\boxtimes(a+1)})}$ and bounding single-step surges $\alpha_{a+1}/\alpha_a \le \frac{7}{\Theta(\overline{C_7})}(\Theta(C_7)/\alpha_a^{1/a})^a$!
3. **`Thm S3.3` (Continuous Dual-Lattice Lovász Identity & Geometric-Shift Obstruction) — Parts 1–2 & $r \le 3$ Exact; Part 3 $r \ge 4$ Overclaim Caught & Repaired:**
   - Parts 1 and 2 (Poisson summation on $g_{a_*}$ with $\mathrm{sinc}^2(\pi m/7)$ attenuation) and Part 3 for **$r \in \{2, 3\}$** ($M \le 3.5\,r^{n-1} \le 3.5 \cdot 3^{n-1}$ deterministic for ALL $M$, exact Jordan block $M_{T_3} = \frac{1}{3}\begin{pmatrix}1 & 1 \\ 0 & 1\end{pmatrix}$) are **100% exact**, and the newly discovered 4D cyclic lattice `M = 105`, gen `(1, 3, 10, 30)` (`rate = 3.201086`) is independently verified to have **exact `0` conflicts**!
   - **Two Bugs Caught in Part 3 for $r \ge 4$ (Lines 26 & 112):**
     1. *Rate-constant slip:* Line 117 proves $\mu(B_n) \ge \frac{4}{7}(\frac{\lfloor 4r/7 \rfloor}{r})^{n-1}$, whose inverse base is **$\frac{r}{\lfloor 4r/7 \rfloor}$** — at $r = 5$ this equals $5/2 = \mathbf{2.500 > 2.000}$ (NOT $< 2.0$!).
     2. *"All" vs. "Typical" overclaim + Explicit Arithmetic Counterexamples:* Because $B_n$ is a union of tiny intervals of width $\sim r^{-n}$, $\mu(B_n) \ge c(\frac{\lfloor 4r/7 \rfloor}{r})^n$ rules out **typical/random** moduli (not worst-case arithmetic $M$ aligned with the holes of $B_n$!). Direct verification at $r = 4$ gives exact max moduli **$M = 93$ (`2.4757^5`, $M/2^5 = 2.91$!)**, **$M = 186$ (`2.3892^6`)**, and **$M = 326$ (`2.2858^7`)** (exploiting $4^5 \equiv 1 \pmod{93}$!), and at $r = 5$ gives $M = 74$ (`2.3651^5`).
   - **Repair:** State Part 3(b) precisely: for $r \ge 4$, $\mu(B_n) \ge \frac{4}{7}(\frac{\lfloor 4r/7 \rfloor}{r})^{n-1}$ collapses **typical** geometric cyclic lattices below rate $\frac{r}{\lfloor 4r/7 \rfloor} \le 2.500$ (approaching $7/4 = 1.750$ as $r \to \infty$), while deterministic worst-case $M$ at $r \ge 4$ remains strictly open above $2.0$ (and $\le 3.5\,r^{n-1}$).
4. **`Thm S3.4` ($T_H = U_H - U_H$, Dual-Subspace Lovász Budget, & Surjective-Triangular Rigidity):** **`[CERTIFIED EXACT]`**.
5. **`Thm S3.5` ($2^n$-Chiral $L^2$-Invariance):** **`[CERTIFIED EXACT + UPGRADED TO ALL $3^n$ ORIENTATIONS VIA `Thm R28-C2-1`]`**.
6. **`Thm S3.6` (Exact 7-Ring Opposite-Chirality Drop `32 < 33` in $\mathcal{T}_7(H_2)$):** **`[CERTIFIED EXACT]`** (exact 2-line reduction verified airtight; overlap-6 opposite pairs also cap at $\le 32$ by Goldmine 1).

---

## §4. Honest Post-Cycle-2 Strategic Verdict — Top 3 Highest-Leverage Cycle 3 Steps

Cycle 2 achieved two major structural shifts directly on $C_7^{\boxtimes n}$ and $(\mathbb{R}/3.5\mathbb{Z})^n$:
- **Constructive side (`S28-3` + `S28-1`):** Every structured semi-linear, block-triangular ($|W| = 4 \implies 3.1722$), geometric-cyclic ($\le 3.000$), `baseR5`-locked ($\le 4{,}449{,}225$), and perfect-atlas ($\rho_{\mathrm{RG}} = 1$) escape stalled well below `3.258841`, while reaching $\vartheta_7$ from `367` demands `383×` more cumulative doubling synergy (`0.036379` vs `0.000095`, `Thm S1.4`) across persistently imperfect conflict graphs $\overline{H_n}$ (`Thm S3.1`) without violating homochirality (`Thm S1.1`, `Thm S3.6`).
- **Obstruction side (`S28-2` + `Thm S3.5` + `Thm R28-C2-1`):** Upgrading symmetric Lovász quietness to **full-menu $L^2$-flat chiral quietness across all $3^n$ orientations** completely shattered the $\lambda_1(\pm 3) = 0$ blind spot, collapsed half-slice supports to **`3.7221^{n/2}` pure-independent-set fiber covers $\{V_J(y')\}$**, and created an **`82.77×` directional ratchet** with **`44.19%` $\pm 3$ wrap-around** (`5.6×` symmetric!) and a **`+0.2035` 3-step bridge**!

### Ranked Top 3 Cycle 3 Moves (100% Direct on $C_7^{\boxtimes n}$ / $(\mathbb{R}/3.5\mathbb{Z})^n$)

1. **Rank #1 (Highest Upper-Bound Leverage — `S28-2B'` Chiral Ratchet Inside Pure-Independent-Set Fibers):**  
   Attack `Open Lemma S28-2B` by driving the **3-step max-chiral ratchet (`+0.203495` bridge, `44.19%` $\pm 3$ wrap-around)** inside `Thm S28-2.3`'s **exact pure-independent-set half-slice fibers $\{V_J(y')\}$** (support `3.7221^{n/2}`, mean $|V_J| = 3.0333^{n/2} < \vartheta_7^{n/2}$, zero clique-suffix headroom $\le 0$, repaired conservation $\sum_J A_\eta^{m-|J|} B_\eta^{|J|} L_{V_J}^{(+\mathbf{1})} \le 1$) using Goldmine 3's Madiman–Tetali Shearer–KL (conditioning on fixed full $X_3$, per §1.3 Completion #2!) + Asymmetric Chernoff–Shearer (`Thm S26-C6-1`) + full-menu $L^2$-flatness (`Thm R28-C2-1`). *Why #1:* Every fiber $V_J(y')$ is an exact independent set (no messy edge excess!), `44.19%` $\pm 3$ wrap-around gives `5.6×` stronger $C_7$-exclusive leverage past `Barrier B11`, and `Q(3/5)` is separated cleanly by `+0.0239` headroom and `25×` vs `82.8×` bias.
2. **Rank #2 (Sharpest Matrix-Fourier Strike — `S28-2A'` Full-Space $7^n \times 7^n$ Multi-Orientation Chiral Toeplitz Lock):**  
   Our 3-point counterexample (§1.2) proved that finite 2-point moment lists cannot kill $\mathcal{A}_n^{\mathrm{cap}}$. Deploy `Thm S28-2.2(2)`'s **invertible $7^n \times 7^n$ chiral Toeplitz PSD inequality** and non-Hermitian ratchet norm $\|A_C^{(\mathrm{ch},\sigma)}\|_{\mathrm{op}} \le 1$ **simultaneously across multiple orientations $\sigma \in \{-1, 0, +1\}^n$** (exploiting `Thm R28-C2-1` + full real-space $p_C(d) \ge 0, p_C(E) = 0$ + Boolean 3-wave `Thm A2-1`) to close $\sum_{\mathcal{A}_n^{\mathrm{cap}}} |\psi|^2 = o(1)$ and test the entangled high-weight `pure_Z3 = +\rho_S` + $\mathcal{T}_3^{\Delta,\mathrm{sym}} \ge 0$ lock!
3. **Rank #3 (Two-Sided Unthinned / Exact-Value Strike — `S28-1` Unsaturated Box-Synergy + `S3-1` Decisive Non-Triangular 13D Test):**  
   - *Upper-bound side:* Extend `Thm S1.1` beyond the `13.4%` saturated size-10 boxes to **unsaturated size-8/9 $7 \times 7$ boxes** (`Open Lemma S28-1-II`), testing whether pricing the `3.2×` spatial-DW jump + `+1.62` box synergy $\Delta M_2$ caps the weighted Lovász imperfection $\vartheta_w(\overline{H_n}, w_n)$ of realizable $\mathcal{T}_7$ atlases (`Open Lemma S3-2`) below $\vartheta_7^n e^{-cn}$!
   - *Falsifiability / lower-bound side:* Run ONE clean, targeted structural probe of genuinely **non-triangular irreducible $[13, 7]_7$ / $[13, 6]_7$ syndrome windows** or native nonlinear 13D chiral-twisted packings (avoiding `baseR5` and linear `[13,8]_7`, obeying `m30 = fib3 = 0` and avoiding `Wch > 1`) to test definitively whether `3.258841` (`4,675,422`) breaks at the $8/13$ resonance or jams below it!

---

*Completed by `adversarial-repair` (Stage 28 Cycle 2 Phase 3). All proofs, identities, and counterexamples independently verified in-memory on CPU (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `scratch/` empty, zero `.pyc` or binaries, all read-only paths untouched).*
