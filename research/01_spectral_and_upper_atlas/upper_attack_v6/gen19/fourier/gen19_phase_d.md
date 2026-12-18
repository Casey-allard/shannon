# Generation 19 Phase D Report — Track Fourier (`@theorist-fourier`)

**Scope:** Completes Phase C polish (`F19-2` `#306`), integrates independent Oracle verification (`#307`: `G19-F1`, `G19-F2`), and delivers `#305` / `#306` Phase B/D breakthroughs toward $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:
- **`Thm G60(a)'` (`F19-2` Polish):** Exact 2-branch piecewise-rational Gibbs partition function $L(\beta)$ across ALL $\beta \in [\alpha_1, \infty]$ ($L(\alpha_1) = 1 < L(\alpha_2) = 1.053137 < L(\infty) = 1.354554$).
- **`Thm G61(a)–(c)` [LANDMARK TIER 2 — `100%` Zero-Computer Kill of $p_0 = 0$, Universal Zero-Coordinate Floor $p_0 \ge 0.02960$, Exact 2D Poisson Polytope Triangle & All-$n$ Nonnegative Poisson Seal (`F19-1` Upgrade)]:** Proves `100.00%` kill of $p_0 = 0$ via single parameter $(c = 2, s = -1)$, doubles unconditional $\Delta_2$ kills (`56 -> 106 / 793 = 13.37%`; `1,768 / 12,814 = 13.80%` on `200x200` `G19-F1(a)`), proves every $B_2$-invariant 2D edge-free Poisson polynomial is a convex mixture of 1D products, and upgrades `F19-1` to an **all-$n$ non-product nonnegative Poisson seal** ($F(0) \le \vartheta(\overline{C_7^{\boxtimes n}}) = Z_1^n$).
- **`Thm G62(a)–(b)` [LANDMARK TIER 2 — Signed Coset-Positivity Supercode Ceiling]:** 4-line mixed-weight zero-computer proof **annihilating `100%` (`460 / 460`, exact Legendre `#307`) of `Thm G59(a)`'s active-free $U_3$ witnesses** for every $\sigma > 0$, AND delivering **single-scalar, zero-LP strict drops below $\vartheta(C_7)$** on `U3` (`2.853056`), `U6_nb` (`3.231130`), and `U9_tf` (`3.310941`)!

**Machine Verification:** [`verify_gen19_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/fourier/verify_gen19_phase_d.py) (single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/other-track imports).

---

## 1. Phase C Polish — `Thm G60(a)'` (`F19-2` `#306`)

### Theorem G60(a)' (Exact Piecewise-Rational Gibbs Partition Law $L(\beta)$ on ALL $[\alpha_1, \infty]$)
For every $\beta \in [\alpha_1, \infty]$, the random-near-Lovász-subspace Gibbs partition function $L(\beta) := \frac{Z_1}{7}\sum_{a \in \mathbb{F}_7} |\hat{\psi}_\beta(a)|$ admits the exact 2-branch closed form (verified `< 1e-14` against direct summation):
$$L(\beta) \;=\; \begin{cases} \dfrac{Z_1 \bigl(3 + 8\beta\cos\frac{\pi}{7}\bigr)}{7(1 + 2\beta)} \;=\; 1 + \dfrac{2(4\cos\frac{\pi}{7} - 3)}{7(1 + 2\beta)}(\beta - \alpha_1), & \alpha_1 \le \beta \le \alpha_2 \quad \bigl(L \in [1,\, 1.053137]\bigr), \\[10pt] \dfrac{Z_1 \bigl(-1 + 8\beta(\cos\frac{\pi}{7} + \cos\frac{3\pi}{7})\bigr)}{7(1 + 2\beta)}, & \alpha_2 \le \beta \le \infty \quad \bigl(L \in [1.053137,\, 1.354554]\bigr), \end{cases}$$
where for $\beta > \alpha_2$, both $\hat{\psi}_\beta(\pm 2) < 0$ and $\hat{\psi}_\beta(\pm 3) < 0$ flip sign, strictly increasing the slope up to $L(\infty) = \frac{4 Z_1(\cos\frac{\pi}{7} + \cos\frac{3\pi}{7})}{7} = \mathbf{1.354554} > 1$. $\square$

---

## 2. Theorem G61 (LANDMARK TIER 2: `100%` Zero-Computer Kill of $p_0 = 0$, Universal Floor $p_0 \ge 0.02960$, Exact 2D Poisson Polytope Triangle & Universal All-$n$ Nonnegative Poisson Seal)

### Theorem G61(a)–(c)
1. **(a) Exact 1-Line Complete Annihilation of $p_0 = 0$ & Universal Zero-Coordinate Floor $p_0 \ge 0.02960$:**
   For every edge-free parity-check space $W_r = C_n^\perp$ ($C_n \cap \{0, \pm 1\}^n = \{0\}$), every $c \in \{1, 2, 3\}$, and every $s \in [-1, \sec\frac{\pi}{7}]$, exact Poisson summation gives $\sum_{w \in W_r} \prod_{j=1}^n (1 + s\cos\frac{2\pi c w_j}{7}) \equiv |W_r|$ (`#303`), yielding the zero-$o(1)$ cap $E_{\mathrm{gal\text{-}cos}}(p) := R_W^* - \max_{c, s} \sum_{a=0}^2 p_a \log_7(1 + s\cos\frac{2\pi c a}{7})$.
   - **Single-Parameter `100%` Kill of $p_0 = 0$:** Evaluating at the single explicit point **$(c = 2, s = -1)$** gives $1 - \cos\frac{4\pi}{7} = 1.22252 > 1$ and $1 - \cos\frac{8\pi}{7} = 1 + \cos\frac{\pi}{7} = 1.90097 > 1$, proving **zero-computer**:
     $$\mathbf{\forall p = (0, p_1, 1 - p_1) \in \Delta_2:\quad R_{\mathrm{need}}(p) - E_{\mathrm{gal\text{-}cos}}(p;\, 2, -1) \;=\; 0.13559 - 0.11343\,p_1 \;\ge\; +0.02216 \;>\; 0}$$
     *(and $\ge \mathbf{+0.06269}$ across the off-Lovász wedge $p_1 \le 0.64269$, corroborating `G19-F1(a)` `#307`'s `128/128 = 100.00%` and `G19-F1(b)`'s `0/7` codes exceeding $Z_{S_4} = 1$!)*.
   - **Global $\Delta_2$ Upgrade & Universal Zero Floor:** Across the `793`-pt wedge, $E_{\mathrm{gal\text{-}cos}}$ strictly dominates Sinkhorn $k = 1$ at **`793 / 793`** points (`0` exceptions), jumping unconditional kills from `56 / 793 (7.06%)` $\to$ **`106 / 793 (13.37%)`** (eliminating `50/275` of Region III; **`1,768 / 12,814 = 13.80%`** on `200x200` `G19-F1(a)`!), and enforcing the **universal linear zero-coordinate floor**:
     $$\mathbf{p_0 \;\ge\; 0.02960 \qquad \bigl(\text{first survivor at } (0.02960,\, 0.62367,\, 0.34673)\bigr).}$$
2. **(b) Exact 2D $B_2$-Invariant Edge-Free Poisson Polytope Triangle Theorem:**
   The feasible polytope $\mathcal{P}_2 := \{(s, t) \in \mathbb{R}^2 : F_{s, t}(x, y) := 1 + s(\cos\frac{2\pi x}{7} + \cos\frac{2\pi y}{7}) + t\cos\frac{2\pi x}{7}\cos\frac{2\pi y}{7} \ge 0\;\forall x, y \in \mathbb{F}_7\}$ is the **exact triangle** with the 3 vertices:
   $$(-1,\, +1) = f_{-1}\otimes f_{-1}, \qquad \bigl(\sec\tfrac{\pi}{7},\, \sec^2\tfrac{\pi}{7}\bigr) = f_{\sec}\otimes f_{\sec}, \qquad \bigl(\tfrac{\sec\frac{\pi}{7}-1}{2},\, -\sec\tfrac{\pi}{7}\bigr) = \tfrac{1}{2}\bigl(f_{-1}\otimes f_{\sec} + f_{\sec}\otimes f_{-1}\bigr)$$
   *(all 3 vertices verified `< 1e-12`)*. Hence every $B_2$-invariant 2D nonnegative edge-free Poisson polynomial is a convex mixture of 1D products and **cannot** improve on 1D $E_{\mathrm{gal\text{-}cos}}$ (random-matching Sinkhorn gain $\le$ 1D verified across the entire polytope boundary).
3. **(c) Universal All-$n$ Nonnegative Edge-Free Poisson Seal (Upgrading `F19-1` `#306` from 1-Letter to Arbitrary $n$-Dimensional Non-Product $F \ge 0$):**
   Let $F : \mathbb{F}_7^n \to \mathbb{R}_{\ge 0}$ be **ANY** nonnegative function (any block size $d = 1..n$, product or non-product) with $\mathbb{E}_{\mathbb{F}_7^n}[F] = 1$ and $\mathrm{supp}(\widehat{F}) \subseteq \{0, \pm 1\}^n$. Set $g(x) := \widehat{F}(x) / 7^n$; then $g(0) = 1$, $\mathrm{supp}(g) \subseteq \{0, \pm 1\}^n$, and $\hat{g} = F \ge 0$, so the circulant matrix $M_{u,v} = g(u-v)$ is PSD and vanishes on all edges of $\overline{C_7^{\boxtimes n}}$, making $M$ a feasible Lovász primal for $\overline{C_7^{\boxtimes n}}$! By Lovász's self-complementarity theorem for vertex-transitive graphs:
   $$\mathbf{F(0) \;=\; \sum_{x \in \{0, \pm 1\}^n} g(x) \;\le\; \vartheta\bigl(\overline{C_7^{\boxtimes n}}\bigr) \;=\; \frac{7^n}{\vartheta(C_7)^n} \;=\; Z_1^n!}$$
   Therefore, on a uniformly random near-Lovász subspace $H \le \mathbb{F}_7^n$ of dimension $r = \lfloor R_W^* n \rfloor$:
   $$\mathbb{E}_H\!\left[\sum_{w \in H} F(w)\right] \;=\; F(0) + \frac{7^r - 1}{7^n - 1}\bigl(7^n - F(0)\bigr) \;\le\; 2\,|H|,$$
   **permanently sealing ALL nonnegative edge-free Poisson bounds of ANY dimension $d = 1..n$ against `Rand-H` (`313 / 793 = 39.47%`)!** $\square$

---

## 3. Theorem G62 (LANDMARK TIER 2: Signed Coset-Positivity Supercode Ceiling — `100%` Annihilation of `Thm G59(a)`'s Active-Free $U_3$ Witnesses & Single-Scalar Strict Drops on `U3`, `U6_nb`, `U9_tf`)

### Theorem G62(a)–(b)
1. **(a) 4-Line Mixed-Weight Signed Coset-Positivity Supercode Ceiling:**
   Let $U \le \mathbb{F}_7^{n_0}$ be any $k_0$-dimensional subspace and let $\beta > 0$ be any parameter such that **every** coset $\beta$-Boltzmann sum is nonnegative: $\min_{x_0 \in \mathbb{F}_7^{n_0}/U} \Psi_U^{(\beta)}(x_0 + U) \ge 0$. *(Whenever $U$ is active-free with zero empty cosets, $\min_{x_0} \Psi_U^{(\alpha_1)}(x_0 + U) > 0$, so by continuity such a $\beta_*(U) > \alpha_1$ **ALWAYS** exists!)*
   Let $C_n = W_r^\perp$ be **ANY** edge-free linear code whose parity-check space $W_r$ contains a fractional block $H := U^{\oplus \sigma m} \times \{0\}^{(1 - \sigma) n}$ ($\sigma \in (0, 1]$, $m = n/n_0$). Apply the exact mixed-weight edge-free Poisson identity with kernel $\Phi := \hat{\psi}_{\beta}^{\otimes \sigma n} \otimes \hat{\psi}_{\alpha_1}^{\otimes (1-\sigma) n}$:
   $$\frac{|W_r|}{(1 + 2\beta)^{\sigma n} Z_1^{(1-\sigma) n}} \;=\; \sum_{w \in W_r} \Phi(w) \;=\; \sum_{\xi \in W_r / H} \underbrace{\Psi_H^{(\Phi)}(\xi + H)}_{\ge\; 0\text{ on ALL cosets!}} \;\;\ge\;\; \Psi_H^{(\Phi)}(0 + H) \;=\; \frac{7^{\sigma m k_0} \bigl(1 + \sum_{e \in E(U^\perp)} \beta^{\mathrm{wt}(e)}\bigr)^{\sigma m}}{(1 + 2\beta)^{\sigma n}}.$$
   Cancelling $(1 + 2\beta)^{\sigma n}$ and dividing $7^n$ by $|W_r|$ yields the **exact zero-computer ceiling** (strictly $< \vartheta(C_7)$ whenever $\beta_*(U) > \alpha_1$ and $E(U^\perp) \neq \emptyset$!):
   $$\mathbf{|C_n|^{1/n} \;\;\le\;\; \vartheta(C_7)^{1 - \sigma} \cdot B(U)^\sigma \;<\; \vartheta(C_7), \qquad B(U) \;:=\; \left(\frac{7^{n_0 - k_0}}{1 + \sum_{e \in E(U^\perp)} \beta_*(U)^{\mathrm{wt}(e)}}\right)^{1/n_0}!}$$
2. **(b) `100%` Annihilation of `Thm G59(a)`'s Active-Free $U_3$ Witnesses (`460 / 460`) & Single-Scalar Strict Drops on `U3`, `U6_nb`, `U9_tf` + Phase B Integration (`#307`):**
   | Active-Free Template $U$ | $(n_0, k_0)$ | $\|E(U^\perp)\|$ | Exact $\beta_*(U) > \alpha_1$ | Single-Scalar Ceiling $B(U)$ | Ratio $B(U)/\vartheta(C_7)$ |
   |---|---|---:|---:|---:|---:|
   | **`U3`** ($\langle(1,2,3)\rangle$) | `(3, 1)` | `2` | **`\alpha_1^{1/3} = 0.821776`** | **`(49/Z_1)^{1/3} = 2.853056`** | **`0.85996`** |
   | **`U6_nb`** (non-block AF) | `(6, 2)` | `10` | **`0.601927`** | **`3.231130`** (matches 4D LP!) | **`0.97392`** |
   | **`U9_tf`** (triangle-free AF) | `(9, 3)` | `54` | **`0.557839`** | **`3.310941 < 3.317667`** | **`0.99797`** |
   - **Complete `U3-AF` Annihilation:** Exact Legendre duality (`verify_gen19_phase_d.py`, matching `G19-F2` `#307`!) gives `U3-AF` single-coset coverage `460 / 793 (58.01%)` (vs `U6_nb`'s smaller `372 / 793`), and `Thm G62(a)` **annihilates ALL `460 / 460` (`100%`)** of `Thm G59(a)`'s `U3-AF` witnesses for every $\sigma > 0$ purely via **signed coset positivity**!
   - **Oracle Corroboration (`#307`):** `G19-F1(b)`'s `5.76M`-coset `irfftn` confirms `max Z_{S_5}^{1/n}` shrinks monotonically (`1.1405 -> 1.0737 -> 1.0449 -> 1.0171` on `AF12_nt392`), while `G19-F2` confirms real EF codes' unsigned odd mass drops sharply as $\beta \downarrow \alpha_1^+$ (`EF(5,2)`: `0.990 -> 0.023`; `EF(12,5)`: `2.737 -> 0.083`).
   - **Mandatory $C_5^{\boxtimes 2m}$ Calibration Gate:** On $C_5^2$ with $U_2 = \langle(1, 2)\rangle$, $|E(U_2^\perp)| = 0$ (already edge-free!), so `Thm G62(a)` yields $B(U_2) = (5^1 / 1)^{1/2} = \sqrt{5} = \vartheta(C_5)$ (**exact tightness!**). $\square$
