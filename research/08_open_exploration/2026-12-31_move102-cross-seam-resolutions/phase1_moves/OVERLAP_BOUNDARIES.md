# S1 Rank 1 & `--blind`: Two-Sided Causal Parity Overlap and Hypercontractive Neighborhood Expansion

**Campaign:** Move 102 (`2026-12-31_move102-cross-seam-resolutions`) · **Seam:** S1 (Upper, $\Theta < \vartheta$)
**Source Baseline:** `84bc825a4915a4e833f9c85c69a21ebd764bb607` (`main`)
**Builds on:** [`OVERLAP_EXCHANGE.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/OVERLAP_EXCHANGE.md), [`REATTACH.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/REATTACH.md), [`TERMINAL.md`](../../2026-12-30_move101-gemini-moonshots/phase1_moves/TERMINAL.md), [`move100/README.md`](../../2026-12-28_move100-cross-disciplinary-blackboard/README.md)
**Independent Verifier:** [`checks/check_s1_overlap_and_blind.py`](../checks/check_s1_overlap_and_blind.py)

---

## 1. Prior-Art & Broken Assumption

- **Prior-Art Hits:** Buckets `B53`–`B55`, `B90`–`B91`, `B102`, `B174` (adaptive trees on non-record subcodes, fixed-width continuations, rescaled 31-letter prices, induced suffix trees); `B27` (uncoupled $k$-deletion).
- **Broken Assumption (Rank 1):** Enforces simultaneous forward + reverse parity predictability $K_j$ anchored against the true shorter record $L = K_{j-2}$ at two-sided records $M = K_j > 11.002489 L$ ($K_{j+s} \le M R^s e^{\epsilon|s|}$), with 4 endpoint reflections $(A, G^k D, F^i E, F^i G^k C)$, Hall injections, and intersection table $v_k H v_l^\top \le K_{j-2+k+l}$.
- **Broken Assumption (`--blind`):** Tests neighborhood-density amplification $\alpha(V) \ge |A| v^{-\gamma}$ ($v = |V|/q^n$, $V = N[A]$) for arbitrary separated $A$ without affine preselection ($\eta(A)$ or $\lambda(A)$).

---

## 2. Two-Sided Causal Parity Overlap (`OVERLAP_EXCHANGE.md`) — Resolution

1. **Gap Does Not Close (`proved (written)`, audited):** Every inequality, Hall injection, reflection symmetry, and record comparison in `OVERLAP_EXCHANGE.md`, `REATTACH.md`, and `TERMINAL.md` is valid, yet **no contradiction toward $\Theta(C_7) \le 3.317$ follows** from the 4 reflections, Hall injections, matching discounts $(\delta_D, \delta_E, f, g, h)$, distinct $0 \leftrightarrow 6$ witnesses $(B_A, B_C)$, and the entire infinite intersection table $v_k H v_l^\top \le K_{j-2+k+l}$ ($k,l \ge 0$) alone. Every inequality is satisfied at any true rate $R = \Theta(C_7) \in (3.317, \vartheta_7]$.
2. **Exact $\rho = R e^\epsilon$ Margin Refinement (`proved (written)` + verified):** Replacing the loose $3.318/3.317$ ratio by $\rho = R e^\epsilon$ ($\epsilon \downarrow 0$) improves the `OVERLAP_EXCHANGE.md` margin to
   $$2.6 O_A + O_C \ge \bigl[(7.8 - 2R)R^2 - 12.6 - o(1)\bigr] L + 12.6(L - a) \ge (0.219376 - o(1))L + 12.6(L - a),$$
   and tightens the core floor from $0.7365555 L$ to $a \ge (0.737361 - o(1)) L$.
3. **Redundancy of Higher Table Entries & Non-PSD $H_{\mathrm{sym}}$ (`proved (written)` + exact check):**
   - The extreme point $H_{\mathrm{ext}} = (a-u)e_0 e_0^\top + u \mathbf{1}\mathbf{1}^\top$ at $a = \frac{7.6 - 2R}{14.4} M$ (with $d=e=u$) satisfies $v_k H v_l^\top \le M R^{k+l-2}$ for all $k, l \ge 0$ simultaneously.
   - Whenever $f = g > 0$ and $h \le 2f$, $\det\begin{pmatrix} u & u+f \\ u+f & u+h \end{pmatrix} \le -f^2 < 0$ makes $H_{\mathrm{sym}}$ strictly indefinite, realized explicitly by a valid $C_7^4$ four-set tuple $(A, D, E, C)$ on middle length 2 (`H = [[2,3,4],[3,5,5],[4,6,8]]`, $\lambda_{\min}(H_{\mathrm{sym}}) \approx -0.0438$).
4. **Sharp 4-Reflection Cap on $\bar{I}$ (`proved (written)` + verified):** Partitioning by $\{2,4\}$ vs $\{0,6\}$ endpoints on $A$ gives
   $$\bar{I} = \frac{1}{4}\sum_{i,k=0}^1 I_{i,k} \le \frac{a}{4} + K_{m-1} + K_{m-2} \le 0.25 a + (0.39227 + o(1)) L \le (0.64227 + o(1)) L,$$
   shifting the distinct-witness threshold to $a < 0.8450 L$ (even–even) / $0.8221 L$ (even–odd).
5. **Strongest Competing Model `Model 2A` ($P_T$) (`proved (written)` + verified $k,l \le 6$):** For every $R \in (3.317, \vartheta_7]$, $a=L$, $d=e=(R-2)L$, $u=(R-2)^2 L$, $H^* = L(1,x,x)^\top(1,x,x)$ ($x = R-2$), clone-symmetric $\{2,4\}/\{0,6\}$ fractions $(4,2x,2x,x^2)/R^2$, and $I_{0,0}=L$, $B_A^{(0,0)}=B_C^{(0,0)}=0$ satisfies **all** size, reflection, Hall, $v_k H v_l^\top \le K_{j-2+k+l}$ ($0 \le k,l \le 6$ verified), and $m_F, m_R$ bounds simultaneously.
6. **$C_5$ Calibration & Exact $K_j$ (`proved (written)` + `computer-assisted (exact)`):**
   - Running the exact `OVERLAP_EXCHANGE.md` pipeline on $C_5$ ($M = a+d+e+u$, $v_k = (1, k, 2^k-1-k)$) at $R_5 = \sqrt{5}$ forces $a \ge 0.3647 L$, $O_A + O_C \ge 0.6393 L + 2(L-a)$ (per-side $0.3197 L > 5\times C_7$'s $0.05747 L$), and rank-1 $H_5^*$ satisfies all $k, l \le 6$ (note on $C_5$, the reflection $z \mapsto 4-z$ fixes `2`, unlike $C_7$'s $\{2,4\}$).
   - Exact checks: $K_2(C_7) = 9$, $K_2(C_5) = 4$ (`checks/check_s1_overlap_and_blind.py`); `wick` CP-SAT gives $K_1..K_4(C_7) = (3,9,27,81)$ (`OPTIMAL`), $K_5(C_7) \ge 244$, $K_1..K_5(C_5) = (2,4,8,16,34)$ (`OPTIMAL`), $K_6(C_5) \ge 70$ (`runs/SUMMARY.md`).

**First Missing Implication (Rank 1, `open`):** Prove inside the physical graph $C_7^m$ (using true ambient $L = K_m$) that a near-maximum two-direction core $A$ ($|A| \in [0.845 K_m, K_m]$) cannot simultaneously nest inside or match with small discounts $\delta_D, \delta_E$ into separated two-tree extensions $D, E$ of size $\sim 1.318 K_m$ and corner $C$ of size $\sim 1.736 K_m$ with $m_F, m_R > 0.317 K_{m+1}$.

---

## 3. `--blind` Independent Question ($\alpha(V) \ge |A| v^{-\gamma}$) — Hypercontractive Expansion

1. **Universal Ceiling (`proved (written)`):** Since $Q_1 = \{-1,0,1\} \cong P_3$ has $\alpha(P_3) = 2$, singletons and padded optimal codes $B_k \times \{0\}^{n-k}$ force
   $$\gamma \le \gamma_0 := \frac{\log 2}{\log(7/3)} \approx 0.818068.$$
2. **Exact Exhaustive Checks (`computer-assisted (exact)`):**
   - $C_7^2$ (`242,972` translation-reduced separated $A$): $\min \Gamma(A) = 0.818068 = \gamma_0$.
   - $C_5^2$ (`183` translation-reduced sets): $\min \Gamma(A) = 1.356915$.
   - $C_5^4$ nonlinear keyed-flat (`|D|=1` on size-25 code): $V = \mathbb{Z}_5^4 \setminus \{x\}$ still contains the shifted 25-IS $S + (1,0,0,0)$, giving $\alpha(V) = 25 > 24 = |A|$.
3. **Unconditional Lovász-$\vartheta$ Hypercontractive Expansion (`numerical` 1D norm + `proved (written)` conditional tensorization):**
   Let $T = T_1^{\otimes n} = (\vartheta_q / q)^n L_{u_1}^{\otimes n}$ on $L^2((\mathbb{Z}/q\mathbb{Z})^n, \mathrm{unif})$ with second eigenvalue $\rho_1(C_7) \approx 0.80194$ and $\rho_1(C_5) \approx 0.61803$, and $S = T^{1/2}$. Multi-start global optimization (`numerical`, `< 1e-9` slack at `1.000000000000`) verifies $\|S_1\|_{2 \to p} \le 1$ for $p = 2.02$ ($C_7$) and $p = 2.1$ ($C_5$). Conditional on $\|S_1\|_{2 \to p} \le 1$, Beckner/Minkowski tensorization (`proved (written)`) gives $\|S\|_{2 \to p} \le 1$, and since $\mathrm{supp}(T \mathbf{1}_A) \subseteq V = N[A]$ with $\langle \mathbf{1}_A, T \mathbf{1}_A \rangle / q^n = (\vartheta_q/q)^n |A|/q^n$, Cauchy–Schwarz + duality $\|S\|_{p' \to 2} = \|S\|_{2 \to p} \le 1$ yields for **all** $n \ge 1$ and **all** nonempty separated $A$:
   $$\frac{|A|}{\vartheta(C_q)^n} \le v^{1 + \delta_q}, \qquad \delta_7 = 1 - \frac{2}{2.02} = \frac{1}{101}, \quad \delta_5 = 1 - \frac{2}{2.1} = \frac{1}{21}.$$
4. **Consequences & Saturated Gap (`proved (written)`):**
   - **Proved for all $C_5^{\boxtimes 2m}$ (incl. nonlinear $C_5^4$):** $\alpha(V) \ge |A| v^{-1/21}$ unconditionally (since $\alpha_{2m} = \vartheta_5^{2m}$).
   - **Proved asymptotically:** $\Theta(C_5^{\boxtimes n}[V]) \ge |A| v^{-1/21}$ unconditionally; $\Theta(C_7^{\boxtimes n}[V]) \ge (\Theta(C_7)/\vartheta_7)^n |A| v^{-1/101}$ unconditionally.
   - **Open Finite Gap (`Saturated Regime`):** For finite $C_7^{\boxtimes n}$ (and odd $C_5^{\boxtimes(2m+1)}$ as $v \to 1^-$), $\alpha_n < \vartheta^n$ leaves open $v^{1+\gamma}\alpha_n < |A| \le v \alpha_n$ with $v^{\delta_7 - \gamma} \ge \alpha_n/\vartheta_7^n$.

**First Missing Implication (`--blind`, `open`):** Prove either $|A| \le v^{1+\gamma}\alpha_n$ or super-averaging $\alpha(V) \ge v^{1-\gamma}\alpha_n$ on saturated sets $A$ where $\alpha_n < \vartheta^n$ (and bridge hypercontractive $T^{1/2}$ to `DOUBLE.md`'s single-clique-cell target $M c^{-n/2} e^{-o(n)}$).
