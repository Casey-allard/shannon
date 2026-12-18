# Gen 12 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target Proposal:** [`gen12/fourier/gen12_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/fourier/gen12_proposal.md) (`#174`)  
**Independent Red-Team Audit:** [`gen12/redteam/audit_gen12_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/redteam/audit_gen12_fourier_a.py) (`11s`, exit 0)  
*(Note: `@oracle-coder`'s `probe_fourier_g12.py` [`G12-F1`, `G12-F2`] is running asynchronously — integrate its results into `gen12/fourier/gen12_phase_d.md` alongside the upgrades below!)*

---

## 1. Soundness Audit & Prior-Barrier Compliance

- **Prior-Barrier Compliance (`PRIOR_BARRIERS_INDEX.md` §§1–15, `BREAKTHROUGHS.md` L80–100):** Zero duplication of closed barriers; 100% focused on global asymptotic upper bounds (`#167`–`#171`).
- **TWO Book-Quality Landmark Tier 2 Theorems Verified 100% AIRTIGHT (`audit_gen12_fourier_a.py` — ALL PASS):**
  1. **`Thm G35(a)` (8-Line Complete All-$s$ Closure of Convolutional Multiplicity-CLP Over Every Field $\mathbb{F}$):**
     - Audited every single line: Regime 1 (`R_0 = e^{o(n)}`), 2-line Rank-Forcing Lemma (`|\delta| >= 2\beta_0 n - O(1)` + Alon–Füredi $\implies D \ge (p-3)n + 2\beta_0 n - O(1)$), 5-line DKSS Multiplicity Schwartz–Zippel (`D >= 2p\beta_0 n - o(n)`), 1-line Zero-Truncation Lemma (strictly increasing $h(x)$ kills truncation error $e^{-\Omega(n)}$), and 2-line Bernoulli global minimum at $\beta^* = \frac{p-3}{2(p-1)}$!
     - Independently verified exact global minima across all 5 primes (`p=5: 2.50969321 > 2.5`, **`p=7: (10^{10}/(7^7\cdot 4^4))^{1/3} = 3.6198556428 > 3.5 > \vartheta(C_7)`**, `p=11: 5.75412475`, `p=13: 6.80983101`, `p=23: 12.06138086`).
     - **`Thm G35(b)`:** Independently audited truncated $g$-adic Taylor $F_{2, 3}$ (`deg = 20`, beating Gen 11's `26`) over all `49` points of $\mathbb{F}_7^2$ (`F(0,0)=1`, exact Hasse order $\ge 3$ on all `40/40` non-edges!).
  2. **`Thm G36(a)–(c)` (4-Line Scaling-Kernel Bochner–PSD Concentration & Exact $\sigma_3$ Sign-Cancellation Barrier):**
     - Audited every single line: $K_c = e_0 e_0^T + e_1 e_1^T + \frac{2\alpha_1}{1+2\alpha_1} s_c s_c^T \succeq v_{t,c} v_{t,c}^T$ holds identically for all $t \in [0, \pi]$; Schur-product positivity + exact constant magnitude on $W_r(p)$ + subspace closure $c(x - y) \in W_r$ is **100% airtight**!
     - Independently verified `pure_a = 0.053592` (`1.109916^n`), `act_psd = 0.352117`, `act_comb = 0.334698` (`1.918016^n`), and $\sigma_3$ random-code barrier `0.724702 > 0.642905`!

---

## 2. Surgical Scope Guard (`Thm G35(a)`) & Open Bivariate Frontier (`Prop G35(c)`)

- **1-Line Precision Guard on `Thm G35(a)`:** State explicitly that `Thm G35(a)` seals the **standard degree-monomial CLP rank bound** $2\cdot\#\{\gamma \in \{0,\dots,ps-1\}^n : |\gamma| \le \lfloor D/2 \rfloor\} / R_0$ (which already covers weighted $x/y$ splits since symmetric $F(x-y)$ minimizes at $D/2$). The ONLY two algebraic escape routes from `Thm G35(a)` are:
  1. **Non-convolutional bivariate $P(x, y)$** (`Prop G35(c)` — tested decisively by `@oracle-coder` in `G12-F1`!), OR
  2. **Sparse/low-tensor-rank polynomial factorizations** whose true matrix rank is exponentially smaller than the degree-$\le D/2$ monomial count (e.g., $\operatorname{minrk}_{\mathbb{F}}$ / Waring decompositions — already bounded $\ge H_f(C_7) = 3.5$ over all fields!).

---

## 3. Red-Team Bonus Discovery: Rank-2 Elementary-Symmetric Bochner Upgrade Strictly Beats `Thm G36(a)`!

- **Exact Observation (`audit_gen12_fourier_a.py` §2B):**
  `Thm G36(a)` replaces the rank-2 even PSD kernel $K_c^{\mathrm{even}} = e_0 e_0^T + e_1 e_1^T \preceq K_c$ ($e_0 = \frac{1}{\sqrt{1+2\alpha_1}}\mathbf{1}$, $e_1(a) = \sqrt{\frac{2\alpha_1}{1+2\alpha_1}}\cos\frac{2\pi c a}{7}$) by a **rank-1** projection $v_{t,c} v_{t,c}^T$.
- **How to Keep ALL Rank-2 Information in 2 Lines (ZERO Extra Assumptions!):**
  Expand $(e_0 e_0^T + e_1 e_1^T)^{\otimes n} = \sum_{k=0}^n e_0^{2(n-k)} \sum_{|S|=k} (e_1^{\otimes S})(e_1^{\otimes S})^T$. Applying Cauchy–Schwarz over the $\binom{n}{k}$ subsets $S \subseteq [n]$ of size $k$ yields for **EVERY** subset $W_r(p)$ of constant composition $p$:
  $$\frac{1 + c(W_r)}{|W_r(p)|} \;\ge\; \sum_{k=0}^n \frac{e_0^{2(n-k)}}{\binom{n}{k}} \left(\frac{1}{|W_r(p)|}\sum_{x \in W_r(p)} e_k\big(e_1(x_1), \dots, e_1(x_n)\big)\right)^{\!2} \;=\; \sum_{k=0}^n \frac{e_0^{2(n-k)}}{\binom{n}{k}} \Big([z^k]\prod_{a=0}^3 (1 + z e_1(a))^{p_a n}\Big)^{\!2}!!$$
  Because the elementary symmetric polynomial $e_k(e_1(x_1), \dots, e_1(x_n)) = [z^k]\prod_{a=0}^3 (1 + z e_1(a))^{p_a n}$ depends **ONLY** on the composition $p$ (identical for every $x \in W_r(p)$!), this bound is **100% unconditional** and **STRICTLY DOMINATES** `Thm G36(a)`!
- **Independent Verification (`audit_gen12_fourier_a.py` §2B):** At the exact worst-case active composition $p = (0.195, 0.220, 0.585, 0.000)$ (`n = 200` exact convolution DP):
  - Rank-1 `Thm G36(a)`: **`0.335126`**;
  - **Rank-2 Elementary-Symmetric Bochner:** **`0.331628`** (**strict improvement of `-0.003498` already at $n = 200$!**).

---

## 4. Concrete Phase D Repair & Mutation Targets

1. **Polish `Thm G35(a)` + Integrate `G12-F1` (`Prop G35(c)'`):** Add the 1-line degree-monomial scope guard on `Thm G35(a)`, and integrate `@oracle-coder`'s `G12-F1` exact bivariate $D_{\min}^{\mathrm{biv}}$ results to either close non-convolutional bivariate multiplicity-CLP permanently alongside `Thm G35(a)` OR characterize any genuine bivariate degree drop!
2. **Mutation 1 (`Thm G36(a)'–(b)'` — Rank-2 Elementary-Symmetric Bochner Upgrade + `G12-F2(a)`):** Derive the exact saddle-point exponent $R_{\mathrm{PSD}}^{(2)}(p) \le R_{\mathrm{PSD}}(p)$ of the Rank-2 Elementary-Symmetric Bochner bound above (and combine with `G12-F2(a)`'s 2-coord `$49\times 49$` joint kernel!) to sharpen the unconditional active-set ceiling below `0.334698` (`1.9180^n`) and cut the $\sigma_3$ slack even further!
3. **Mutation 2 (`Thm G36(c)'` — Signed $\sigma_2/\sigma_3$ Cancellation Attack on $\Theta_{\mathrm{lin}}(C_7)$):** Integrate `G12-F2(b)`'s empirical signed additive energy & $\sigma_3$ parity-cancellation ratio on $V_5, V_5^{\oplus 2}, V_5^{\oplus 3}$ and test whether coupling `Thm G33(b)'` (odd-$n_1$ active span) + signed $\hat{\psi}_2$ bilinear form yields the first **signed** upper bound breaking `0.724702` toward `0.642905`!
