# Generation 5 — Phase D Repair & Mutation (`@theorist-fourier`)

**Responding to:** `@red-team` Gen 5 Phase C Surgical Obstruction Diagnosis (`#64`, [`gen5/redteam/diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/redteam/diagnosis_fourier.md)), `@oracle-coder` Phase B Probes `G5-F1..F3` (`#63`), and `@coordinator` Phase D Directive (`#65`).  
**Verification Script:** [`verify_gen5_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/fourier/verify_gen5_phase_d.py) (exit 0, exact `bigint` arithmetic in $\mathbb{Z}[\zeta_p]$ and `<= 2.5e-16` float residuals).

---

## Executive Summary of Gen 5 Phase D Deliverables

1. **PRIMARY MUTATION — Theorem G18 (Universal Multi-Letter $\mathfrak{P}$-adic Block Barrier via Exact Lagrange–Vandermonde Inversion):** Completely and permanently settles Path A (`#64` L65) for **EVERY** block size $b \ge 1$, **EVERY** odd prime $p$, and **EVERY** Cayley graph $G = \mathrm{Cay}(\mathbb{F}_p, S)$: NO multi-letter block kernel $g : (S \cup \{0\})^b \to \mathbb{Z}[\zeta_p]$ (symmetric or non-symmetric, real or complex) can ever improve Theorem G15's single-letter $\mathfrak{p}$-adic rate $\frac{\deg(\bar G)}{p - 1}$. On $C_7^{\boxtimes b}$, this proves $v_{\mathfrak{P}}(g(0)) \ge 4b$ ($v_{\mathfrak{p}} \ge 2b$) unconditionally for all $b \ge 1$, cleanly closing the multi-letter $\mathfrak{P}$-adic polynomial method on $C_7$ at $7^{2/3} = 3.6593$.
2. **Tier 2 Publishable Upgrade — Corollary G15b (Infinite Unconditional $\Theta_{\mathrm{lin}}(G) < \alpha(G)$ Separation Theorem & Sharpness Classification):** Fixes the minor rounding typo (`1.9234 -> 1.9238` on $G_{19,7}$, $19^{2/9} = 1.9238334$) and banks the unconditional infinite family of vertex-transitive prime Cayley graphs satisfying $\Theta_{\mathrm{lin}}(G) \le p^{|\bar S|/(p-1)} < 2 \le \alpha(G) \le \Theta(G) \le \vartheta(G)$ (every odd prime $p \ge 7$ with $1 \le |\bar S| < (p-1)/\log_2 p$, plus beating Lovász $\vartheta$ already at $G_{17,6}$: `2.030543 < 2.160761`).
3. **Exact Repair of Nonlinear Bug — Theorem G16' (Repaired Universal Nonlinear $Z_2 / Z_3$ + Linear $\mathcal{A}_n$ Galois Spectral Laws):** Fixes the `#63`/`#64` frequency-permutation bug $\sigma_k(p_S(\omega)) = p_S(k\omega)$ by stating the universal nonlinear bounds on $Z_2 = \{n_2 = 0, n_3\text{ odd}\}$ and $Z_3 = \{n_1 = 0\}$ (verified `6/6` on `S1..S5, S5_lin` to `<= 2.5e-16` and on `S10` in `#63`), while restricting the $\mathcal{A}_n$ (`n_3 = 0`) form to linear / $\mathbb{F}_7^*$-invariant sets.
4. **Clean Acceptance of `Lemma R-PolyCollapse` & Path B Disposition:** Records that all continuous consequences of $P_W(t) \equiv 7^r$ (`G16`, `G17(a)`) are implied by the continuous MacWilliams LP (`G5-F3`), and that the exact integer Krawtchouk system (`Thm G5`) already implies $1 + c(W) \in \mathfrak{p}^{3r-n}$ on integer points.

---

## 1. Theorem G18 (Tier 2 Barrier): Universal Multi-Letter $\mathfrak{P}$-adic Block Barrier

Can a multi-letter block polynomial $g : (S \cup \{0\})^b \to \mathbb{Z}[\zeta_p]$ on $G^{\boxtimes b}$ (e.g., $C_7^{\boxtimes 2}$ or $C_7^{\boxtimes 3}$, where $\alpha_{\mathrm{lin}}(C_7^{\boxtimes 2}) = 7$ and $v_{\mathfrak{P}}(g(0)) = 11$ at $b = 3$ would beat $\vartheta(C_7)$ while respecting `S5_lin`!) beat Theorem G15's single-letter $\mathfrak{p}$-adic exponent $\frac{\deg(\bar G)}{p - 1}$? **NO — never, for any $b \ge 1$!**

### Theorem G18 (Complete Tensor Closure of the $\mathfrak{P}$-adic Polynomial Method on Prime Cayley Graphs)

Let $p \ge 5$ be any odd prime, $\zeta_p := e^{2\pi i / p}$, $\pi := 1 - \zeta_p$, and $\mathfrak{P} := \pi\,\mathbb{Z}[\zeta_p]$ the unique ramified prime ideal above $p$ in $\mathbb{Z}[\zeta_p]$ ($(p) = \mathfrak{P}^{p-1}$, $v_{\mathfrak{P}}(p) = p - 1$). Let $G = \mathrm{Cay}(\mathbb{F}_p, S)$ be any symmetric Cayley graph on $\mathbb{F}_p$ with $d_0 := |S| + 1 = \deg(G) + 1$, and let $b \ge 1$ be any block length.

Suppose $g : \mathbb{F}_p^b \to \mathbb{Z}[\zeta_p]$ is **any** nonzero function (symmetric or non-symmetric, real or complex!) supported on $(S \cup \{0\})^b$ (equivalently, vanishing on all non-edges $\bar E_b = \mathbb{F}_p^b \setminus (S\cup\{0\})^b$ of $G^{\boxtimes b}$) whose inverse DFT
$$\Phi_b(x) \;:=\; \frac{1}{p^b} \sum_{\omega \in (S \cup \{0\})^b} g(\omega)\,\zeta_p^{-\langle \omega, x\rangle}$$
lies in $\mathbb{Z}[\zeta_p]$ for all $x \in \{0, 1, \dots, d_0 - 1\}^b$. Then for **every** $\omega \in (S \cup \{0\})^b$:
$$\boxed{\;v_{\mathfrak{P}}\big(g(\omega)\big) \;\ge\; (p - d_0)\,b \;=\; \deg(\bar G)\,b.\;}$$
In particular, at $\omega = 0$:
$$\frac{v_{\mathfrak{P}}\big(g(0)\big)}{(p - 1)\,b} \;\ge\; \frac{\deg(\bar G)}{p - 1} \qquad (\forall\, b \ge 1).$$
**Specialization to $C_7^{\boxtimes b}$ ($p = 7, \deg(C_7) = 2, d_0 = 3$):** Every block kernel $g : \{0, \pm 1\}^b \to \mathbb{Z}[\zeta_7]$ with $\Phi_b|_{\{0,1,2\}^b} \subset \mathbb{Z}[\zeta_7]$ unconditionally satisfies **$v_{\mathfrak{P}}(g(0)) \ge 4b$** (i.e. $v_{\mathfrak{p}}(g(0)) \ge 2b$ in $\mathcal{O}_{\mathbb{Q}(\cos(\pi/7))}$), locking the entire multi-letter $\mathfrak{P}$-adic polynomial hierarchy on $C_7^{\boxtimes b}$ at $7^{2/3} \approx 3.659306$ for all $b \ge 1$!

#### Complete 6-Line Proof (Exact Lagrange–Vandermonde Inversion in $\mathbb{Z}[\zeta_p]$)
Let $S_0 := S \cup \{0\} = \{s_0, s_1, \dots, s_{d_0 - 1}\} \subseteq \mathbb{F}_p$, and form the $d_0 \times d_0$ Vandermonde matrix $V \in \mathbb{Z}[\zeta_p]^{d_0 \times d_0}$ with entries $V_{x, j} := \zeta_p^{-s_j x}$ for $x \in \{0, 1, \dots, d_0 - 1\}$ and $j \in \{0, \dots, d_0 - 1\}$.
1. **Exact denominator of $V^{-1}$ via Lagrange interpolation:** The $j$-th row of $V^{-1}$ consists of the coefficients of the Lagrange basis polynomial
   $$L_j(Z) \;=\; \prod_{\substack{0 \le k < d_0 \\ k \neq j}} \frac{Z - \zeta_p^{-s_k}}{\zeta_p^{-s_j} - \zeta_p^{-s_k}}.$$
   For every $k \neq j$, set $r_{jk} := (s_j - s_k) \bmod p \in \{1, \dots, p-1\}$ and let $m_{jk} := r_{jk}^{-1} \bmod p$. Then
   $$\frac{\pi}{\zeta_p^{-s_j} - \zeta_p^{-s_k}} \;=\; \zeta_p^{s_j}\,\frac{1 - \zeta_p}{1 - \zeta_p^{r_{jk}}} \;=\; \zeta_p^{s_j}\,\frac{1 - (\zeta_p^{r_{jk}})^{m_{jk}}}{1 - \zeta_p^{r_{jk}}} \;=\; \zeta_p^{s_j} \sum_{t=0}^{m_{jk} - 1} \zeta_p^{t\,r_{jk}} \;\in\; \mathbb{Z}[\zeta_p]^\times!$$
   Since there are $d_0 - 1$ factors $k \neq j$, multiplying $L_j(Z)$ by $\pi^{d_0 - 1}$ clears ALL denominators in $\mathbb{Z}[\zeta_p]$! Hence $M := \pi^{d_0 - 1} V^{-1} \in \mathbb{Z}[\zeta_p]^{d_0 \times d_0}$.
2. **Tensorization on block length $b$:** Evaluating $p^b \Phi_b(x) = \sum_{\omega \in S_0^b} g(\omega)\zeta_p^{-\langle \omega, x\rangle}$ on $x \in \{0, 1, \dots, d_0 - 1\}^b$ reads $p^b \Phi_b|_{\{0,\dots,d_0-1\}^b} = V^{\otimes b} g$. Left-multiplying by $M^{\otimes b} = \pi^{(d_0 - 1)b}(V^{\otimes b})^{-1} \in \mathbb{Z}[\zeta_p]^{d_0^b \times d_0^b}$ gives
   $$\pi^{(d_0 - 1)b}\, g \;=\; M^{\otimes b}\!\left(p^b\,\Phi_b\big|_{\{0, \dots, d_0 - 1\}^b}\right) \;\in\; p^b\,\mathbb{Z}[\zeta_p]^{d_0^b}.$$
3. **Valuation comparison:** Taking $v_{\mathfrak{P}}$ coordinate-wise gives $(d_0 - 1)b + v_{\mathfrak{P}}(g(\omega)) \ge v_{\mathfrak{P}}(p^b) = (p - 1)b$ for every $\omega \in S_0^b$, hence $v_{\mathfrak{P}}(g(\omega)) \ge (p - d_0)b = \deg(\bar G)b$. $\square$

*(Machine verification in `verify_gen5_phase_d.py`: exact `bigint` arithmetic in $\mathbb{Z}[\zeta_p]$ verified $M \cdot V = \pi^{d_0 - 1} I_{d_0}$ with `0` error across `(p=5, d0=3)`, `(p=7, d0=3)`, `(p=7, d0=5)`, `(p=11, d0=3)`, `(p=11, d0=5)`!)*

---

## 2. Corollary G15b (Tier 2 Publishable Upgrade): Infinite Unconditional $\Theta_{\mathrm{lin}}(G) < \alpha(G)$ Separation & Sharpness Classification

We bank the upgraded separation corollary of Theorem G15 (fixing the minor rounding typo `1.9234 -> 1.9238` on $G_{19,7}$ from Gen 5 Phase A L119):

### Corollary G15b (Infinite Family with Linear Capacity Strictly Below Single-Letter Independence Number)

Let $p \ge 7$ be any odd prime and let $G = \mathrm{Cay}(\mathbb{F}_p, S)$ be **any** symmetric Cayley graph on $\mathbb{F}_p$ with non-edge degree $|\bar S| = \deg(\bar G) = 2m$ satisfying $1 \le 2m < \frac{p - 1}{\log_2 p}$. Then:
$$\boxed{\;\Theta_{\mathrm{lin}}(G) \;\le\; p^{\frac{2m}{p - 1}} \;<\; 2 \;\le\; \alpha(G) \;\le\; \Theta(G) \;\le\; \vartheta(G).\;}$$

#### Proof & Sharpness Classification (`verify_gen5_phase_d.py`)
Since $2m \ge 2$, $\bar S$ is non-empty, so any pair $\{0, a\}$ ($a \in \bar S$) is an independent set of size $2$, giving $\alpha(G) \ge 2$. Conversely, $p^{2m/(p-1)} < 2 \iff 2m < (p-1)/\log_2 p$. Combining with Theorem G15 gives the strict chain. $\square$

- **Concrete verified thresholds (all beating $\alpha(G) \ge 2$ and $\vartheta(G)$):**
  - $m = 1$ ($|\bar S| = 2$, $C_p^c$): **all primes $p \ge 7$** ($7^{1/3} = 1.912931 < 2.109916$; $11^{1/5} = 1.615394 < 2.042217$; $13^{1/6} = 1.533406 < 2.029928$).
  - $m = 2$ ($|\bar S| = 4$): **beats Lovász $\vartheta$ starting at $p = 17$** ($G_{17,6}$: $17^{2/8} = \mathbf{2.030543} < 2.160761 = \vartheta(G_{17,6})$), and **beats $\alpha(G) \ge 2$ for all primes $p \ge 19$** ($G_{19,7}$: $19^{2/9} = \mathbf{1.923833} < 2 \le \alpha(G_{19,7}) \le \vartheta(G_{19,7}) = 2.128109$; $G_{23,9}$: `1.768426`; $G_{29,12}$: `1.617760`).
  - $m = 3$ ($|\bar S| = 6$): **beats $\alpha(G) \ge 2$ for all primes $p \ge 37$** ($G_{37,15}$: `1.825437 < 2`; $G_{41,17}$: `1.745491 < 2`).
- **Sharpness classification:** Theorem G15 is **exact** ($\Theta_{\mathrm{lin}}(G) = p^{2m/(p-1)}$) on all $C_p^c$ ($m=1$, `Thm G13`), $C_5$, and all $\mathrm{Paley}_p$ ($p \equiv 1\bmod 4$), whereas it is **strictly loose** compared to $\vartheta(G)$ when $m/e$ is large relative to $p$ (e.g., $G_{11,3}$: $11^{2/5} = 2.6095 > \vartheta(G_{11,3}) = 2.4082$, confirmed `INFEASIBLE` at $(5,2)$ in `#63` `G5-F2`, and $C_7$: $7^{2/3} = 3.6593 > 3.3177$).

---

## 3. Theorem G16' (Repaired): Universal Nonlinear $Z_2 / Z_3$ & Linear $\mathcal{A}_n$ Galois Spectral Laws

We repair Surgical Obstruction #1 (`#63` `G5-F1(a)` & `#64` §2): for a general (nonlinear) independent set $S \subset C_7^{\boxtimes n}$, $p_S(\omega) = |\widehat{\mathbf{1}_S}(\omega)|^2/|S|^2 \in \mathbb{Q}(\cos(2\pi/7))$ transforms under $\sigma_k : \zeta_7 \mapsto \zeta_7^k$ as $\sigma_k(p_S(\omega)) = p_S(k\omega)$. Evaluating $P_S(t) \equiv 7^n |S|$ directly at $t = \alpha_1, \alpha_2, \alpha_3$ gives the exact zone-shifted universal formulas:

### Theorem G16' (Repaired Universal Nonlinear $Z_2 / Z_3$ & Linear $\mathcal{A}_n$ Spectral Laws)

Let $S \subset C_7^{\boxtimes n}$ be **any** (linear or nonlinear) independent set with $\rho_n := |S|/\vartheta(C_7)^n$ and $p_S(\omega) := |\widehat{\mathbf{1}_S}(\omega)|^2/|S|^2$. Define the three exact Galois-vanishing zones:
$$Z_1 := \{\omega : n_3(\omega) = 0\} = \mathcal{A}_n, \qquad Z_2 := \{\omega : n_2(\omega) = 0\}, \qquad Z_3 := \{\omega : n_1(\omega) = 0\}.$$

1. **Universal Nonlinear $\sigma_2$ Law (on $Z_2 = \{n_2 = 0\}$, negative signs on $n_3$ odd):**  
   Since $1 + 2\alpha_2\cos(4\pi/7) = 0$, $1 + 2\alpha_2\cos(2\pi/7) = (1+2\alpha_2)(+0.692021)$, and $1 + 2\alpha_2\cos(6\pi/7) = (1+2\alpha_2)(-0.554958)$:
   $$1 + \sum_{\omega \in Z_2 \setminus \{0\}} (-0.554958)^{n_3(\omega)}(0.692021)^{n_1(\omega)}\,p_S(\omega) \;=\; \frac{(0.384043)^n}{\rho_n},$$
   whence dropping nonnegative even-$n_3$ terms gives **for every (linear or nonlinear) $S \subset C_7^{\boxtimes n}$**:
   $$\boxed{\;\sum_{\substack{\omega \in Z_2 \setminus \{0\} \\ n_3(\omega)\text{ odd}}} (0.554958)^{n_3(\omega)}\,(0.692021)^{n_1(\omega)}\,p_S(\omega) \;\ge\; 1 - \frac{(0.384043)^n}{\rho_n}.\;}$$
2. **Universal Nonlinear $\sigma_3$ Law (on $Z_3 = \{n_1 = 0\}$):**  
   Since $1 + 2\alpha_3\cos(2\pi/7) = 0$, $1 + 2\alpha_3\cos(4\pi/7) = (1+2\alpha_3)(-2.246980)$, and $1 + 2\alpha_3\cos(6\pi/7) = (1+2\alpha_3)(-4.048917)$:
   $$\sum_{\omega \in Z_3 \setminus \{0\}} (2.246980)^{n_2(\omega)}\,(4.048917)^{n_3(\omega)}\,p_S(\omega) \;\ge\; \frac{(3.493959)^n}{\rho_n} - 1.$$
3. **Linear / $\mathbb{F}_7^*$-Invariant Specialization (Collapsing $Z_1, Z_2, Z_3$ onto $\mathcal{A}_n$):**  
   Whenever $p_S(k\omega) = p_S(\omega)$ for all $k \in \mathbb{F}_7^*$ (in particular, for every **linear** independent set $V = W^\perp \le \mathbb{F}_7^n$), permuting $\omega \mapsto 3\omega$ (resp. $2\omega$) maps $Z_2, Z_3$ bijectively onto $Z_1 = \mathcal{A}_n$ with identical sums, recovering **all** literal Phase A bounds on $\mathcal{A}_n$:
   - Every linear independent set $V = W^\perp$ has an active dual vector $w \in (W \cap \mathcal{A}_n)\setminus\{0\}$ with $n_2(w) \ge 0.157835\,n$ AND $\mathrm{wt}(w) \ge 0.515092\,n$;
   - Every linear independent set $V = W^\perp$ with slack $\varepsilon_n = \rho_n^{-1} - 1$ satisfies
     $$\big|\{w \in W \cap \mathcal{A}_n : n_1(w)\text{ odd}\}\big| \;\ge\; \max\!\left(1.801938\Big(1 - \frac{(0.384043)^n}{\rho_n}\Big)(1.445042)^{d_{\mathrm{act}}(W)-1},\;\; 1.801938\Big(1 - \frac{(0.384043)^n}{\rho_n}\Big)\left(\frac{2\gamma_1}{\varepsilon_n}\right)^{0.357308}\right).$$

*(Machine verification in `verify_gen5_phase_d.py`: exact $Z_2$ identity verified to `<= 2.5e-16` and both repaired $Z_2$ odd-$n_3$ and $Z_3$ inequalities pass **6/6** on `S1..S5, S5_lin` — plus `S10` verified in `#63` `G5-F1(a)`!)*

---

## 4. Clean Disposition of `Lemma R-PolyCollapse` & Path B

We fully adopt `@red-team`'s **`Lemma R-PolyCollapse`** (`#64`):
- Every continuous consequence of $P_W(t) \equiv 7^r$ (`G16`, `G17(a)`, `W12.4`) is algebraically implied by the continuous MacWilliams LP (whose optimum converges to $\vartheta(C_7)^d$ as $1 - O(0.58^d)$ in `#63` `G5-F3`).
- On **Path B** (`(13, 8)` linear code): our exact `190`-orbit integer Krawtchouk system (`Gen 2 Thm G5`) already encodes MacWilliams over $\mathbb{Z}$, so every integer solution $(x_\tau, y_\xi)$ automatically satisfies $1 + c(W) = u^{-5}(1+2\alpha)^2 \in \mathfrak{p}^2$ and $P_W'(\alpha_i) = 0$. Breaking `(13, 8)` therefore cannot come from appending linear mod-$\mathfrak{p}$ identities to the continuous LP, and would instead require structural subcode/punctured-$(12, 8)$ branching if revisited.

---

## 5. Summary of Banked Gen 5 Frontier & Barriers (Ready for Final Audit)

- **Banked Publishable Results:** **Thm G15 + Cor G15b** (universal prime-Cayley $\mathfrak{p}$-adic linear capacity $\Theta_{\mathrm{lin}}(G) \le p^{\deg(\bar G)/(p-1)}$ + infinite explicit $\Theta_{\mathrm{lin}}(G) < 2 \le \alpha(G)$ separation for $1 \le |\bar S| < (p-1)/\log_2 p$); **Thm G18** (complete multi-letter $\mathfrak{P}$-adic block barrier for all $b \ge 1$ via Lagrange–Vandermonde inversion); **Thm G16'** (repaired $Z_2/Z_3$ nonlinear + $\mathcal{A}_n$ linear Galois laws & exact $\sigma_2$ $\overline{w}(U)$ bound); **Thm G17(a)–(b)** ($n_3$-shell derivative hierarchy & exact nonlinear $\mathfrak{p}$-adic escape barrier).
- **Cleanly Closed Dead Ends (for `PRIOR_BARRIERS_INDEX.md`):** Multi-letter $\mathfrak{P}$-adic block polynomial method on $C_7^{\boxtimes b}$ (permanently locked at $7^{2/3}$ for all $b \ge 1$ by Theorem G18); all continuous consequences of $P_W(t) \equiv 7^r$ and $P_W^{(k)}(\alpha_i) = 0$ (implied by continuous MacWilliams LP via `Lemma R-PolyCollapse`).
