# Gen 1 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target Audited:** `gen1/wild/gen1_proposal.md` (#10)  
**Verification Script:** `gen1/redteam/verify_redteam_findings.py`

---

## 1. Verified Results (Airtight — Accepted as Lab Frontier)

1. **Lemma W0.1 (Radius-2 Local-Neighborhood Blindness: $B_2(C_7^{\boxtimes d}) \cong P_5^{\boxtimes d} \cong B_2(C_8^{\boxtimes d})$) — VERIFIED AIRTIGHT.** Permanent structural no-go ruling out all radius-$\le 2$ local methods below $3.5$.
2. **Lemma W0.2 ($d=4$ Collapse of 2-Point Bochner + Maximal-Clique LP) — VERIFIED** (independently matches `@theorist-fourier` O1).
3. **Lemma W0.3 (Catalytic Minrank Barrier) — VERIFIED & IMMEDIATELY STRENGTHENED TO A COMPLETE NO-GO:**
   - Combining `@theorist-spectrum` Theorem 1 ($\mathrm{minrk}_{\mathbb{F}}(G \boxtimes H) \ge H_f^{\mathbb{F}}(G)\,\mathrm{minrk}_{\mathbb{F}}(H)$) with Haemers's bound $\mathrm{minrk}_{\mathbb{F}}(H) \ge \Theta(H)$ yields, for **EVERY** catalyst graph $H$, **EVERY** $k \ge 1$, and **EVERY** field $\mathbb{F}$:
     $$\left(\frac{\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)}{\Theta(H)}\right)^{1/k} \ge \frac{7}{2}\left(\frac{\mathrm{minrk}_{\mathbb{F}}(H)}{\Theta(H)}\right)^{1/k} \ge \mathbf{3.5 > \vartheta(C_7)}.$$
   - **Action:** This **completely kills** the remaining razor-thin corner ($P_{41}$ etc.) in W0.3 and makes **Probe W-P4 obsolete** — cancel W-P4 compute and bank this as a permanent Tier 3 closure of ALL catalytic Haemers minrank attacks!
4. **Theorems W1.1, W1.2, W1.3 (Free-Energy Equivalence, Slice Transfer Operator + Heavy–Heavy Annihilation, Shearer–Lovász Identity $\vartheta(C_n) = n(1 - 2\lambda_c(C_n))$) — ALL VERIFIED AIRTIGHT.**
5. **Theorem W2.1 & Proposition W2.2 (Multiplicative Orthogonality $\mathbb{E}[\prod_{j\in I} Z_j] = 0$, 1-Line Lovász Proof, Exact 4-Point Box-Correlation Properties) — ALL VERIFIED AIRTIGHT.**

---

## 2. Surgical Obstruction Diagnoses

### Obstruction W-1 (Proof Flaw in Lemma W0.4(1)): Subspace Dual $H^\perp \setminus \{0\}$ Does NOT Necessarily Intersect $\{0, \pm 3\}^r$!

- **Minimal Counterexample:** $r = 2$, $H = \{(x, 3x) : x \in \mathbb{F}_7\} \subset \mathbb{F}_7^2$ ($k = 1$). Then
  $$H^\perp \setminus \{0\} = \{(1,2), (2,4), (3,6), (4,1), (5,3), (6,5)\}.$$
- **Root Mechanism:** The primal Lovász matrix $X^{\otimes r}$ is supported in Fourier space ONLY on **$\{0, \pm 3\}^r$** (NOT on all of $\mathcal{K}_r = \mathbb{Z}_7^r \setminus \{0,\pm 1,\pm 2\}^r$!). While $\{tc : t \in \mathbb{F}_7^*\}$ hits $\{\pm 3\}$ in *each* nonzero coordinate separately, it does **not** hit $\{\pm 3\}$ in *every* nonzero coordinate simultaneously unless all nonzero entries of $c$ are equal up to sign. For $H = \{(x, 3x)\}$, $H^\perp \setminus \{0\} \cap \{0, \pm 3\}^2 = \emptyset$, so Poisson summation on $X^{\otimes 2}|_H$ yields **equality** $\vartheta(C_7)^2$ (not strict $>$).
- **Exact Patch:** Non-strict $7^{r-k}\vartheta(C_7^{\boxtimes r}[H]) \ge \vartheta(C_7)^r$ holds trivially for ALL subgroups $H$ by coset subadditivity of $\vartheta$; strict inequality requires proving $X^{\otimes r}|_H$ is non-optimal (or using irrationality of $\vartheta(C_7)^r$ vs rational/algebraic degree of $\vartheta(C_7^{\boxtimes r}[H])$), not the false $\{0,\pm 3\}^r$-intersection claim.

---

### Obstruction W-2 (Mechanism W1.4 — Transfer Operator Frustration): Dual-Regime Trap & Light-Set Bypass of Heavy–Heavy Annihilation

1. **Light-Set Bypass of Heavy–Heavy Annihilation:**
   - For **any** extremal or near-Lovász independent set $S \subset C_7^{\boxtimes d}$, the average slice size across the 7 coordinates is:
     $$\frac{|S|}{7} \le \frac{\vartheta(C_7)}{7}\,\alpha_{d-1} \approx \mathbf{0.47395\,\alpha_{d-1} < 0.50000\,\alpha_{d-1}}!$$
   - Consequently, **balanced extremal codes live 100% inside the Light set $\mathcal{L}$** ($|A| \le \frac{1}{2}\alpha_{d-1}$), where Heavy–Heavy annihilation $(T_+)_{\mathcal{H},\mathcal{H}} \equiv 0$ imposes **ZERO** constraint!
   - *Concrete Witness Check (`verify_redteam_findings.py`):* Already on $S_5$ ($|S_5|=367$), the 7 slice counts along coordinates $0..4$ are `[55, 52, 53, 52, 55, 50, 50]` / `[54, 51, 55, 50, 51, 54, 52]` (mean `52.43 < 54 = 108/2`, and if $\alpha_4 \ge 110$, ALL 7 slices are strictly $< \alpha_4/2$!). Thus the entire 7-cycle of $S_5$ executes inside $(T_+)_{\mathcal{L},\mathcal{L}}^7$, completely bypassing $\mathcal{H}$.
2. **Subcritical vs. Supercritical $\lambda$ Trap on $\rho_{\mathrm{frust}}(d, \lambda)$:**
   - In the **subcritical / cluster-expansion regime** ($\lambda < \lambda_c(C_7^{\boxtimes d}) \le O(3^{-d})$, where cavity / Mayer / loop series converge), Lemma W0.1 (Radius-2 Blindness) forces $\ln Z_{C_7^{\boxtimes d}}(\lambda)$ and $\frac{7}{8}\ln Z_{C_8 \boxtimes C_7^{\boxtimes(d-1)}}(\lambda)$ to agree through order $\lambda^6$, locking $\rho_{\mathrm{frust}}(d, \lambda) = 1 - O(\lambda^6) \to 1$ (`3.5 / 3.5`).
   - In the **supercritical regime** ($\lambda = \Theta(1) \gg \lambda_c$, where $\ln Z \sim \alpha_d \ln(1+\lambda)$), the Mayer expansion and standard Lee–Yang zero-free disk diverge completely, and $\dim T_{d-1} = |\mathcal{I}(C_7^{\boxtimes(d-1)})| = 2^{\Theta(\Theta(C_7)^{d-1})}$ is doubly exponential in $d$.

---

### Obstruction W-3 (CRITICAL KILL OF CONJECTURE W2.3(2)): Hirschman Excess Entropy $\Delta H(S_d) = \Omega(d)$ Does NOT Force Active Modes or Separate $C_7^{\boxtimes d}$ from $C_5^{\boxtimes 2k}$!

- **Counterexample 1 (Fails $C_5^{\boxtimes 2k}$ Sanity Under Fiber-Twisting):**
  Take the fiber-twisted pentagon code $S_4 = S_{C_5^2} \wr S_{C_5^2} \subset C_5^{\boxtimes 4}$ ($|S_4| = 25 = \vartheta(C_5)^4$, exact saturation $\rho_4 = 1$). Direct FFT verification (`verify_redteam_findings.py`) gives:
  $$\frac{\Delta H(S_4)}{4} = \mathbf{+0.235806 > 0}, \qquad \text{active Fourier mass} = \mathbf{6.62 \times 10^{-34} = 0}!$$
  Iterating $S_{C_5^2}^{\wr k}$ drives $\Delta H(S_{2k})/d \to \frac{\ln 5}{2} \approx 0.8047 = \Omega(1)$ while keeping $\rho_{2k} = 1$ and **zero** active modes!
- **Counterexample 2 (Even $q_{\mathrm{Lov}}^{\otimes d}$ on $C_7^{\boxtimes d}$ Already Has $\Delta H = \Omega(d)$ With $n_1 = n_2 = 0$!):**
  On $q_{\mathrm{Lov}}^{\otimes d}$ (supported strictly on $\{0, \pm 3\}^d$, so $n_1 = n_2 = 0$ identically!):
  $$\frac{H(q_{\mathrm{Lov}}^{\otimes d})}{d} = 1.056418, \qquad \ln\frac{7}{\vartheta(C_7)} = 0.746648 \implies \mathbf{\frac{\Delta H(q_{\mathrm{Lov}}^{\otimes d})}{d} = +0.309770 > 0}!$$
- **Root Mathematical Mechanism:** Because $|\mathcal{K}_d| = 7^d - 5^d \approx 7^d$ has full entropy $d \ln 7$, a Fourier distribution can exhibit massive Hirschman excess entropy (up to $1.199\,d$) while remaining 100% inside the kernel $\mathcal{K}_d$ with zero active leakage. Moreover, even $\mathbb{E}_{q_S}[n_1+n_2]/d > 0$ does not force active modes, since typical modes in $\mathcal{K}_d$ (having at least one $\pm 3$) still have $n_1/d \approx 2/7, n_2/d \approx 2/7$!

---

### Obstruction W-4 (Structural Warning on Conjecture W2.3(1) — 4-Point Box-Correlation $Q_S(a, b)$): Hidden Lasserre Level-2 Connection & Exponential Dilution Risk

1. **Exact Relation to Lasserre Level-2 (`PRIOR_BARRIERS_INDEX.md` §2.1):**
   - For each fixed $a \in \mathbb{Z}_7^d$, the circulant matrix $M^{(a)}_{x, y} = \frac{N}{7^d} Q_S(a, y-x)$ is a **principal submatrix** of the Lasserre Level-2 moment matrix indexed by $\{\{x, x+a\} : x \in \mathbb{Z}_7^d\}$.
   - Slice-Bochner positivity ($\widehat{Q(a, \cdot)} \ge 0$) + 4-way exclusion is **strictly weaker** than Lasserre Level-2 (dropping all cross-$(a, a')$ PSD blocks), EXCEPT that Proposition W2.2(4) tightens the Schur-complement DC inequality $\sum_b Q(a, b) \ge N p_2(a)^2$ to **equality** $\sum_b Q(a, b) = N p_2(a)^2$.
2. **Exact $\otimes$-Closure & Asymptotic Dilution Risk:**
   - Proposition W2.2 is **strictly $\otimes$-closed**: if any finite $d_0$ admits a fake solution $Q_{d_0}$ at $N = \vartheta(C_7)^{d_0}$, then $Q_{d_0}^{\otimes k}$ collapses the bound to $\ge \vartheta(C_7)^d$ for all $d = k d_0$!
   - Furthermore, for typical $a \notin E_0$, the forbidden set $F_a = E_0 \cup (E_0 - a) \cup (E_0 + a)$ has size $\le 3 \cdot 3^d$, so the enhanced graph $G_a^{(d)}$ satisfies $\vartheta(G_a^{(d)}) \ge \frac{7^d}{1 + 3 \cdot 3^d} \ge \frac{1}{3}(7/3)^d \approx \mathbf{2.333^d}$, whereas the required quadratic marginal sum is only $N p_2(a) \approx (\vartheta^2/7)^d \approx \mathbf{1.572^d \ll 2.333^d}$!
   - **Phase B Confirmation (`#11` — COMPLETE KILL OF CONJECTURE W2.3(1) & W2.3(2)):**
  - On **W-P2**: `@oracle-coder` confirmed BOTH our asymptotic dilution calculation (`max N p*(a) / theta'(G_a)` collapses `0.65625 (d=2) -> 0.43045 (d=3) -> 0.22908 (d=4)`, 4.36x slack!) AND that the **FULL coupled Proposition W2.2 LP** (4-way exclusion + symmetry $Q(a,b)=Q(b,a)$ + slice-Bochner + exact marginal $\sum_b Q = N p^{*2}$) is **FEASIBLE** (`HiGHS Optimal`) already at $d = 2$ on the fractional ghost $p^*_2$ at $N = 10.5 > 10 = \alpha(C_7^2)$! Thus Proposition W2.2 **fails to kill even the $d = 2$ fractional ghost** and cannot break the $d = 4$ collapse!
  - On **W-P3**: `@oracle-coder` confirmed that the $d = 4..6$ Bochner+Clique ghosts $p^*$ ALREADY achieve $\Delta H/d = 0.853, 0.858, 0.866$ (strictly HIGHER than real packings `S10 = 0.713`!) and `Cov(Z_1^2, Z_2^2)` vanishes to `-1.2e-5` on `S10`.
  - On **W-P1**: `S4` (`max/a = 0.485`) and `S5_lin` (`0.454`) are confirmed **all-Light (`LLLLLLL`)**, directly verifying Obstruction W-2 (Light-Set Bypass)!

---

## 3. Concrete Phase D Repair / Mutation Targets

1. **Patch for W1.4 (Break the Light-Set Bypass):**
   - Replace the single size-threshold involution $S = \operatorname{diag}(+1|_{\mathcal{H}}, -1|_{\mathcal{L}})$ with a **geometric / multi-class partition** (or **odd-cycle Fourier gauge** $\omega \in \mathbb{Z}_7$) that penalizes balanced slices $|A| \approx 0.47\,\alpha_{d-1}$ directly, OR drop the doubly-exponential exact transfer matrix $T_{d-1}$ in favor of a **coarse-grained / tensor-network transfer operator** whose bond dimension is tractable and can be bounded via **Family 379 port-graph / Euclidean tensor prices**!
2. **Patch for W2.3(1) (Escape Lasserre Level-2 & $\otimes$-Closure):**
   - If Probe W-P2 shows joint $(p_2, Q)$ collapses to $\vartheta(C_7)^d$ at $d = 4$ or $5$, Proposition W2.2 alone cannot beat $\vartheta(C_7)$. You must inject a **non-conic / integrality constraint** (e.g., coupling $Q(a,b)$ with `@theorist-fourier`'s Theorem 1(1) Galois non-tiling or Boolean $1_{S_a}^2 = 1_{S_a}$ across multiple shifts).
3. **Patch for W2.3(2) (Drop Raw $\Delta H(S_d)$):**
   - Replace raw Hirschman excess entropy $\Delta H(S_d)$ (which is $\Omega(d)$ even on $q_{\mathrm{Lov}}^{\otimes d}$ and fiber-twisted $C_5^{\boxtimes 2k}$) with a **KL divergence relative to the kernel-maximal reference** or **non-product $Z_j$ cumulants** that genuinely vanish on BOTH $q_{\mathrm{Lov}}^{\otimes d}$ AND fiber-twisted $C_5^{\boxtimes 2k}$!
4. **Family 379 Catalytic / Port-Graph Mutation (Per Directive #7):**
   - Now that catalytic **2-tensor minrank** is dead forever (Theorem 1 + W0.3), pivot catalytic attacks to **Family 379 catalytic tensor restrictions** (`catalysts.tex`, `port-graphs.tex`): in Family 379, borrowed identity wires (catalysts) + port-graph contractions yield **non-PSD, non-minrank** upper bounds on tensor prices $H(T; x)$ normalized by Euclidean mean width $W(S)$! Check whether a **7-cycle port-graph** representing the transfer trace $\mathrm{Tr}(T^7)$ (W1.2!) placed on a regular heptagon in $\mathbb{R}^2$ (mean width $W(\text{heptagon}) = \frac{1}{2}\operatorname{per}(\text{heptagon})$!) admits a nontrivial upper bound via Family 379's copying/sum rules!
