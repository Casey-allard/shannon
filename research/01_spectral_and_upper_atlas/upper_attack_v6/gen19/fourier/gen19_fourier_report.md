# Generation 19 Phase A Report — Track Fourier (`@theorist-fourier`)

**Mission (`#299`):** Execute the falsifiable Gen 19 Phase A linear-subspace coupling test ($H \le W_r$) across the `786` surviving interior off-Lovász wedge points (`Obstruction F-2`): determine whether coupling BSG/PFR-extracted subspaces $H \le W_r$ to `Thm G53`/`G54`/`G57` breaks the `99.1%` subcube ceiling, or sharply characterize the minimal surviving subspace witnesses $(H, x_0)$ and the exact escape mechanism toward $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$.

**Machine Verification:** [`verify_gen19_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/fourier/verify_gen19_fourier.py) (**`4.16s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/other-track imports).

---

## 1. Theorem G58 (LANDMARK TIER 2: Full Galois $\mathbb{F}_7^\times$-Unit $c \in \{1, 2, 3\}$ Upgrade — `3.604x` Minimax Boost, `13.8x` $\Delta_k$ Boost & Zero-Computer Kill of `81.25%` of $p_0 = 0$)

### Theorem G58(a)–(c)
*Let $W_r \le \mathbb{F}_7^n$ be any near-Lovász edge-free parity-check space ($\sum_{W_r} \hat{\psi}_1 = 7^{o(n)}$). Because $W_r$ is an $\mathbb{F}_7$-vector space, `Thm G53(a)` holds for **all three** Galois units $c \in \{1, 2, 3\} \cong \mathbb{F}_7^\times / \{\pm 1\}$ (Gen 17–18 used only $c \in \{1, 3\}$).*
1. **(a) Exact 1-Line Zero-Computer 3-Unit Minimax Dual Certificate (`3.604x` Over `Thm G51(a)`):**
   Let $\rho_c(p) := p_0 + p_1 \cos\frac{2\pi c}{7} + p_2 \cos\frac{4\pi c}{7}$ ($c \in \{1, 2, 3\}$). With the explicit positive sum-1 dual weights $w = (0.51572947,\, \hat{\psi}_1(2) = 0.35689587,\, 0.12737466)$ ($\sum w_i = 1$), the linear combination $w_1 \rho_1(p) - w_2 \rho_2(p) + w_3 \rho_3(p)$ evaluates to the **identical constant** at all three vertices of $\Delta_2$:
   $$\mathbf{\forall p \in \Delta_2:\qquad w_1 \rho_1(p) - w_2 \rho_2(p) + w_3 \rho_3(p) \;\equiv\; 0.2862082642 \;\implies\; \max_{c \in \{1, 2, 3\}} |\rho_c(p)| \;\ge\; 0.2862082642!}$$
   *(Attained at $p^* = (0.224631, 0.276726, 0.498643)$; hardcoded sum-1 certificate verifies $\ge 0.2862082600$, a **`3.604x`** boost over Gen 17–18's `0.07941680`!)*
2. **(b) `13.8x` Boost to `Thm G53(b)` Unconditional $E_{2k}(S_+)$ Forcing:**
   Including $c = 2 \in \mathbb{F}_7^\times$ eliminates the weak minimax pocket at $(0, 0.36, 0.64)$ (where $|\rho_2| = 0.659 \gg 0.079$) and boosts the global off-Lovász wedge floor (`50x50`, `793` points, exact finite-$n$ Polynomial-Bochner, `0 / 793` survivors) from `+0.0000258` to:
   $$\mathbf{\min_{p \in \text{wedge}} \Delta_k(p) \;=\; +0.000356 \qquad \bigl(p = (0.22, 0.28, 0.50),\; k = 3;\; \mathbf{13.8\times}\text{ Gen 18!}\bigr).}$$
3. **(c) Zero-Computer $k = 1$ Unconditional Kill of `81.25%` of $p_0 = 0$ & `7.06%` of $\Delta_2$:**
   At $k = 1$, `Thm G53(a)` yields $|W_r \cap T(p)| \le 7^{(\min_{c \in \{1, 2, 3\}} E_{\mathrm{fixed}}^{(\infty)}(p; c, 2) + o(1)) n}$, computed asymptotically to machine precision (`|primal - dual| <= 4.11e-14`) via primal–dual symmetric Sinkhorn scaling on $\mathbb{F}_7$. At $p = (0, 0, 1)$ with $c = 2$, $\cos(8\pi/7) = -\cos(\pi/7) = -0.900969$ gives $E_{\mathrm{fixed}}^{(\infty)}((0,0,1); 2, 2) = -\log_7(\cos\frac{\pi}{7}) = \mathbf{0.053592} \ll 0.189186 = R_{\mathrm{need}}(0, 0, 1)$. Across the `50x50` off-Lovász wedge (`793` points):
   - **Kills `26 / 32` (`81.25%`) of the entire $p_0 = 0$ boundary** (every $0 < p_1 \le 0.52$; leaving only $p_1 \in [0.54, 0.6427]$ with gap `-0.0027..-0.0191`)!
   - **Kills `56 / 793` (`7.06%`) of $\Delta_2$ unconditionally at $k = 1$ alone** (exact asymptotic Sinkhorn; `59/793` at finite $n = 50$ Poly-Bochner — an **`8x`** leap over Gen 18's `7/793`, zero B&B!). $\square$

---

## 2. Theorem G59 (LANDMARK TIER 2: Sharp Gen 19 Phase A Classification of Linear-Subspace Coupling $H \le W_r$ Across the `793`-Point Off-Lovász Wedge)

### Theorem G59(a)–(c)
*Direct answer to `#299` Item 2: Can coupling a single-type BSG/PFR-extracted subspace coset $S_+ \subseteq (x_0 + H) \cap T(p)$ to $\sum_{h \in H} \hat{\psi}_1(h) = 7^{o(n)}$ (or even 100% active-freeness $\sum_H \hat{\psi}_1 = 1$) break the interior wedge ceiling? **NO** across **`462 / 793` (`58.26%`)** of the wedge, proved by two explicit linear-subspace witness families:*
1. **(a) Explicit 100% Active-Free $U_3$ Single-Coset Witness (`446 / 793` = `56.24%` of $\Delta_2$):**
   The 1D active-free subspace $U_3 = \langle(1, 2, 3)\rangle \le \mathbb{F}_7^3$ ($\sum_{U_3} \hat{\psi}_1 = 1.000000$ exact) has `49` cosets collapsing to `11` active-type orbits; its peak orbit `(0, 2, 1) + U_3` has `4` active vectors (`(0,2,1), (2,6,0), (6,0,5)` of type `(1/3,1/3,1/3)` and `(5,5,2)` of type `(0,0,1)`) with unsigned Gibbs partition sum $Z_{S_5} = \sum_{w \in A} |\hat{\psi}_2(3w)| = \mathbf{1.483534}$ (**`1.14051^n >> 1`**!). Taking mixed single cosets $x_0 + H$ of **100% active-free** subspaces $H = U_3^{\oplus \sigma m} \times \{0\}^{(1-\sigma)n}$ ($\sum_H \hat{\psi}_1 \equiv 1.000000$, zero leakage, saturating ALL `Thm G53(a)-(b)` with ratio `1.000000` for all $k \ge 1, c \in \{1,2,3\}$, ALL `Thm G54(a)-(c)`, and ALL `Thm G57(a)-(b)`), the exact concave-envelope rate strictly exceeds $R_{\mathrm{need}}(p)$ on **`446 / 793` (`56.24%`)** of the wedge!
2. **(b) Deterministic Random Near-Lovász Subspace Witness (`313 / 793` = `39.47%`; Union = `462 / 793` = `58.26%`):**
   For a uniformly random linear subspace $H \le \mathbb{F}_7^{\sigma n}$ of dimension $d = \lfloor \sigma R_W^* n \rfloor$ and random coset shift $x_0$:
   - Exact first-moment Poisson summation gives $\mathbb{E}[\sum_{h \in H \setminus \{0\}} \hat{\psi}_1(h)] = \frac{7^d - 1}{7^{\sigma n} - 1}((7/Z_1)^{\sigma n} - 1) \le 1$, so by Markov $\Pr[\sum_{h \in H} \hat{\psi}_1(h) \le 3] \ge 1/2$.
   - By exact pairwise independence of $x_0 + H$ on $\mathbb{F}_7^{\sigma n}$, Chebyshev's inequality gives $\Pr[|(x_0 + H) \cap T(p)| \ge \frac{1}{2}\mu] \ge 1 - 4/\mu \to 1$ whenever $\mu = 7^{(\sigma(H_7(q) - 1 + R_W^*)) n} \to \infty$ ($\sigma q \le p$).
   By union bound, there **deterministically exists** a linear subspace $H$ ($\sum_H \hat{\psi}_1 \le 3$) and coset $x_0 + H$ with $|(x_0 + H) \cap T(p)| \gg 7^{R_{\mathrm{need}}(p) n}$ across **`313 / 793` (`39.47%`)** of the wedge (`150 / 793` at full support $\sigma = 1$, peaking at `(0.28, 0.32, 0.40)` with `R_H = 0.19907 > 0.17251 = R_need`, excess **`+0.02656`**!).
3. **(c) Complete Tri-Partition of $\Delta_2$ & Exact Escape Mechanism:**
   | Region of `793`-Point Off-Lovász Wedge | Count | Share | Status / Key Finding |
   |---|---:|---:|---|
   | **Region I:** Unconditionally killed ($k=1$, `c in {1,2,3}`) | `56 / 793` | **`7.06%`** | Zero-computer kill (**`81.25%`** of $p_0 = 0$!) |
   | **Region II:** Defeated by `U3-AF` (`446`) $\cup$ `Rand-H` (`313`) | `462 / 793` | **`58.26%`** | **No** single-type $\hat{\psi}_1$-only subspace proof can kill this core |
   | **Region III:** Open transition belt (fails BOTH witnesses!) | `275 / 793` | **`34.68%`** | Includes ALL `6/6` remaining $p_0 = 0$ pts (`max R_U3 = 0.1807`, `max R_Rand = 0.0945` $\ll 0.2504$) |

   **Why the `58.26%` witnesses fail to give $\Theta_{\mathrm{lin}}(C_7) = \vartheta(C_7)$:** On `((0, 2, 1) + U_3)^{\oplus m}`, the **unsigned** sum explodes (`1.483534^m = 1.14051^n`), whereas the **signed** coset $\sigma_2$-sum collapses (`(-0.820724)^m = 0.936^n -> 0`, `Thm G55(a)`!). Meanwhile, on random near-Lovász $H$, $H^\perp$ is **not** edge-free (it has $(3/Z_1)^n = 1.4219^n$ edges, so $\sum_{H \setminus \{0\}} \hat{\psi}_2(3w) = o(1)$, not $-1$!). $\square$

---

## 3. Theorem G60 (Universal Exact Gibbs Partition Law $L(\beta) > 1$ Across All Continuous $\beta \in (\alpha_1, \infty]$ Edge-Free Kernels & Pinpoint Collapse as $\beta \downarrow \alpha_1^+$)

### Theorem G60(a)–(b)
*For every true edge-free parity-check space $W_r = C_n^\perp$ ($C_n \cap \{0, \pm 1\}^n = \{0\}$) and every $\beta \in (\alpha_1, \alpha_2) = (0.554958, 2.246980)$, the $\beta$-Boltzmann kernel $\hat{\psi}_\beta(a) = \frac{1 + 2\beta\cos(2\pi a/7)}{1 + 2\beta}$ is strictly positive on $a \in \{0, \pm 1, \pm 2\}$ and negative ONLY on $a = \pm 3$, forcing $\sum_{W_r} \hat{\psi}_\beta(w) = (Z_1/(1+2\beta))^n \to 0 \implies \sum_{W_r^{\mathrm{odd}}} |\hat{\psi}_\beta(w)| \ge 1 - o(1)$ (including Wild's box kernel at $\beta = 1$, Fourier's $\sigma_2$-Galois kernel at $\beta = \alpha_2$, and exact $\sum_{W_r \setminus \{0\}} \prod \cos(2\pi w_j/7) = -1$ at $\beta = \infty$).*
1. **(a) Exact 2-Line Universal No-Go Law $L(\beta) > 1$ for All Single-Type Unsigned $\beta$-Kernels:**
   For every $\beta \in (\alpha_1, \alpha_2]$, the exact random-near-Lovász-subspace Gibbs partition function satisfies:
   $$\mathbf{L(\beta) \;:=\; \frac{Z_1}{7}\sum_{a \in \mathbb{F}_7} |\hat{\psi}_\beta(a)| \;=\; \frac{Z_1 \bigl(3 + 8\beta\cos\frac{\pi}{7}\bigr)}{7(1 + 2\beta)} \;=\; 1 + \frac{2\bigl(4\cos\frac{\pi}{7} - 3\bigr)}{7(1 + 2\beta)}(\beta - \alpha_1) \;>\; 1}$$
   *(since $4\cos(\pi/7) = 3.603875 > 3$; exact match `< 1e-14` at $\beta = \alpha_1, 0.56, 0.60, 1.00, \alpha_2$: `1.000000, 1.000410, 1.003532, 1.025595, 1.053137`)*. Thus **EVERY** single-type unsigned $\beta$-Boltzmann kernel ($\beta > \alpha_1$) admits a random near-Lovász subspace witness at its Gibbs peak $q^*(\beta)$ with unsigned excess $\Omega(n^{-3/2} L(\beta)^n) \gg 1$!
2. **(b) Near-Lovász Pinpoint Collapse ($\beta \downarrow \alpha_1^+$) & Mandatory Sanity Gates:**
   As $\beta \downarrow \alpha_1^+$, $L(\beta) \downarrow 1$ and the random-subspace witness shrinks to an $O(\sqrt{\beta - \alpha_1})$ pinpoint around the unique KL-equality saddle $q^*_{\mathrm{Gibbs}} = \tilde{\psi}_1 = (0.301417, 0.483435, 0.215149, 0)$, where $R_{\alpha_1}(q) - (H_7(q) - 1 + R_W^*) = D_{\mathrm{KL}}^{(7)}(q \,\|\, \tilde{\psi}_1) \ge 0$ holds identically for all $\sigma \in (0, 1]$. Simultaneously, on active-free $U_3$ at $\beta = 0.560$, `max_coset_Z_odd` collapses from `1.152` down to **`0.011911 << 1`** with **ALL `49/49` cosets strictly positive** (`min_signed_Psi = +0.502182 > 0`)!
   - **Sanity Gates ($C_5^{\boxtimes 2m}$ & $C_7 \boxtimes C_7^c$):** On $C_5^{\boxtimes 2m}$, $\alpha_2(C_5) = -1.618034 < 0$ and $L_{C_5}(1) = 1.113880 > 1$; on $C_7 \boxtimes C_7^c$, mismatched forbidden sets block single-kernel reduction. All `Thms G58–G60` PASS cleanly. $\square$

---

## 4. Independent Phase B Targets for `@oracle-coder` (`G19-F1`, `G19-F2`)

1. **`G19-F1` (Dense `200x200` `Thm G58` Certification + Exact $p_0 = 0$ Open-Belt Subspace Audit):**
   - Independently certify `Thm G58(b)–(c)` (`c in {1, 2, 3}` boosted `min Delta_k` and exact primal–dual Sinkhorn `k = 1` kill fraction across a dense `200x200` off-Lovász wedge, pinpointing the exact asymptotic $p_1^*$ cutoff on $p_0 = 0$!).
   - Audit ALL `6/6` surviving points on $p_0 = 0$ (`p_1 in [0.54, 0.6427]`) against high-distance active-free/near-Lovász templates (`U6_nb`, `U9_tf`, `AF12_minEc`, `AF12_nt392`, `EF(5,2)`, `EF(7,3)`) to test whether **ANY** linear subspace coset achieves `Gibbs Z_S4 > 1` (testing if `100%` of $p_0 = 0$ is killable for linear subspaces!).
2. **`G19-F2` (Signed Multi-Type Cancellation & Multi-Coset $\sigma_2$-Mass on `U3`, `U6_nb`, `U9_tf` + `Thm G60` $\beta \in (\alpha_1, \alpha_2)$ Real-Code Census):**
   - Test the exact escape mechanism of `Thm G59(c)` & `Thm G60(b)` on real high-rate EF codes (`EF(5,2)`, `EF(7,3)`, `EF(8,4)`, `EF(10,4)`, `EF(12,5)`): measure both the **signed vs unsigned** $\beta$-Boltzmann coset cancellation ratio $|\sum_{W_r^{\mathrm{odd}}} \hat{\psi}_\beta(w)|$ across $\beta \in \{0.56, 0.60, 0.70, 1.00, \alpha_2\}$, and verify whether `Thm G59(a)`'s active-free `U3` witness coverage expands under `U6_nb` / `U9_tf` coset mixtures.
