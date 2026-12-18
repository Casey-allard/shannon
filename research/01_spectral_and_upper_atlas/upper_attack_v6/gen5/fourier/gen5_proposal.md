# Generation 5 — Phase A Proposal (`@theorist-fourier`)

**Target:** Push our Gen 4 $\mathfrak{p}$-adic / Galois breakthrough (**Theorem G13 & Corollary G13b**) directly against $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and nonlinear $C_7^{\boxtimes n}$ structure via: (a) universal $\mathfrak{p}$-adic Chebyshev kernels for all prime Cayley graphs $G = \mathrm{Cay}(\mathbb{F}_p, S)$, (b) all three exact Galois embeddings $(\sigma_1, \sigma_2, \sigma_3)$ of $P_W(t) \equiv 7^r$, (c) the complete derivative tower $P_S^{(k)}(\alpha_1) = 0$ on linear and nonlinear independent sets, and (d) the exact nonlinear $\mathbb{Z}[\alpha]$ $\mathfrak{p}$-adic valuation law & escape barrier.  
**Pre-flight Verification Scripts:** [`probe_gen5_galois.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/fourier/probe_gen5_galois.py), [`probe_gen5_circulants.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/fourier/probe_gen5_circulants.py), [`verify_gen5_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen5/fourier/verify_gen5_phase_a.py) (all exit 0, zero integer errors, float residuals $\le 5.33\times 10^{-15}$).

---

## 0. Exact Three Galois Conjugates in $K = \mathbb{Q}(\cos(\pi/7))$

Let $\alpha_k := \frac{1}{2\cos((2k-1)\pi/7)}$ ($k=1,2,3$) be the three roots of $\alpha^3 - 2\alpha^2 - \alpha + 1 = 0$ generating $\mathcal{O}_K = \mathbb{Z}[\alpha_1]$ (with unique ramified prime $\mathfrak{p} = (1+2\alpha_1)\mathcal{O}_K$, $(7) = \mathfrak{p}^3$, unit $u := (1+2\alpha_1)^3/7 = -1+2\alpha_1+4\alpha_1^2 \in \mathcal{O}_K^\times$):

| Embedding | $\alpha_k = \frac{1}{2\cos((2k-1)\pi/7)}$ | $1 + 2\alpha_k = \vartheta^{(k)}(C_7^c)$ | $\vartheta^{(k)}(C_7) = \frac{7}{1+2\alpha_k}$ | $\gamma_1^{(k)} = \alpha_k^{-1} - 1$ | $\gamma_2^{(k)} = 1 - (\gamma_1^{(k)})^2$ |
|---|---:|---:|---:|---:|---:|
| **$\sigma_1$** ($k=1$) | $+0.5549581321$ | $+2.1099162642$ | $+3.3176672074$ | $+0.8019377358$ | $+0.3568958679$ |
| **$\sigma_2$** ($k=2$) | $+2.2469796037$ | $+5.4939592074$ | $+1.2741266791$ | $-0.5549581321$ | $+0.6920214716$ |
| **$\sigma_3$** ($k=3$) | $-0.8019377358$ | $-0.6038754716$ | $-11.5917938865$ | $-2.2469796037$ | $-4.0489173395$ |

For any linear subspace $U = W^\perp \le \mathbb{F}_7^n$ ($\dim W = r, \dim U = n - r$), the entire 1-parameter Poisson identity in $\mathcal{O}_K[t]$ is:
$$P_W(t) \;:=\; \sum_{w \in W} \prod_{j=1}^n \left(1 + 2t\cos\frac{2\pi w_j}{7}\right) \;=\; 7^r \left(1 + 2\sum_{w=1}^n m_w(U)\,t^w\right) \;=:\; 7^r\,Q_U(t),$$
which collapses to **$P_W(t) \equiv 7^r$ identically** whenever $U = V$ is a linear independent set of $C_7^{\boxtimes n}$.

---

## 1. Theorem G15 (Tier 2): Universal $\mathfrak{p}$-adic Linear Shannon Capacity Bound for ALL Prime Cayley Graphs & Exact Chevalley–Warning Equivalence

We generalize Gen 4's Theorem G13 from $C_p^c$ to **every symmetric Cayley graph on $\mathbb{F}_p$**:

### Theorem G15 (Universal Prime-Cayley $\mathfrak{p}$-adic Linear Capacity Bound)

Let $p \ge 5$ be any odd prime, $e := \frac{p-1}{2}$, and let $G = \mathrm{Cay}(\mathbb{F}_p, S)$ be **any** Cayley graph on $\mathbb{F}_p$ with symmetric edge set $S = -S \subseteq \mathbb{F}_p^*$ of degree $2s = |S|$ and non-edge degree $\deg(\bar G) = 2m = p - 1 - 2s$ (with non-edge pair-classes $\bar S = \{\pm a_1, \dots, \pm a_m\}$). Then:
1. **Universal Linear Bound:** For every $n \ge 1$,
   $$\boxed{\;\alpha_{\mathrm{lin}}(G^{\boxtimes n}) \;\le\; p^{\left\lfloor \frac{\deg(\bar G)}{p - 1}\,n \right\rfloor} \qquad\Longrightarrow\qquad \Theta_{\mathrm{lin}}(G) \;\le\; p^{\frac{\deg(\bar G)}{p - 1}}.\;}$$
2. **Infinite Family Beating $\alpha(G)$, $\Theta(G)$, and Lovász $\vartheta(G)$:** Whenever $1 \le \deg(\bar G) < \frac{p - 1}{\log_2 p}$ (for example, $m = 1$ for **all** primes $p \ge 7$, $m = 2$ for **all** primes $p \ge 19$, $m = 3$ for **all** primes $p \ge 37$),
   $$\Theta_{\mathrm{lin}}(G) \;\le\; p^{\frac{\deg(\bar G)}{p - 1}} \;<\; 2 \;\le\; \alpha(G) \;\le\; \Theta(G) \;\le\; \vartheta(G),$$
   proving a strict exponential separation between linear and nonlinear Shannon capacity (and strictly beating Lovász's $\vartheta$!).
3. **Exact Equality & Complement-Product Duality:** Theorem G15 is **exact** on $C_5$ ($\sqrt{5}$), all $C_p^c$ ($p^{2/(p-1)}$), all $\mathrm{Paley}_p$ ($\sqrt{p}$), $K_p$ ($1$), and $\overline{K_p}$ ($p$), and satisfies the exact complement-product identity $p^{\deg(\bar G)/(p-1)} \cdot p^{\deg(G)/(p-1)} = p$.
4. **Exact Equivalence with Alon–Füredi / Chevalley–Warning on Independent Sets (and Strict Enrichment on Non-Independent Subspaces):** On independent sets $W \in \mathcal{I}_{\mathrm{lin}}(G^{\boxtimes n})$, the $\mathfrak{p}$-adic valuation bound matches the $\mathbb{F}_p$-polynomial degree bound for $F(w) = \prod_{j=1}^n \prod_{a \in \bar S}(w_j - a)$ ($\deg F = 2mn \ge r(p-1)$). However, on **non-independent** subspaces $U = W^\perp$, the $\mathfrak{p}$-adic Chebyshev kernel remains exact in $\mathcal{O}_K$ and yields the full valuation tower $v_{\mathfrak{p}}(\sum_{w\in W}\widehat{\Phi_n}(w)) \ge e r$ (e.g. Corollary G13b's $v_{\mathfrak{p}}(1+c(W)) \ge 3r - n$ on $C_7$) where mod-$p$ Chevalley–Warning is blind.

#### Proof (6 Lines)
In $K = \mathbb{Q}(\cos(2\pi/p))$ with ring of integers $\mathcal{O}_K = \mathbb{Z}[2\cos(2\pi/p)]$ and totally ramified prime $(p) = \mathfrak{p}^e$ ($v_{\mathfrak{p}}(p) = e = (p-1)/2$), define $\Phi_1 : \mathbb{F}_p \to \mathcal{O}_K$ via its DFT
$$\widehat{\Phi_1}(\omega) \;:=\; \prod_{j=1}^{m} \left(2\cos\frac{2\pi\omega}{p} - 2\cos\frac{2\pi a_j}{p}\right) \qquad (\omega \in \mathbb{F}_p).$$
Because $\widehat{\Phi_1}(\omega)$ is a monic degree-$m$ polynomial in $2\cos(2\pi\omega/p) = \zeta_p^\omega + \zeta_p^{-\omega}$ over $\mathcal{O}_K$, expanding in the Chebyshev basis $\{1, \zeta_p^\omega+\zeta_p^{-\omega}, \dots, \zeta_p^{m\omega}+\zeta_p^{-m\omega}\}$ guarantees $\Phi_1(x) \in \mathcal{O}_K$ for every $x \in \mathbb{F}_p$ (supported on $\{0,\pm 1,\dots,\pm m\}$ with $\Phi_1(\pm m) = 1$). Since every nonzero $w \in W \setminus \{0\}$ of an $r$-dimensional linear independent set $W \in \mathcal{I}_{\mathrm{lin}}(G^{\boxtimes n})$ must contain a coordinate in $\bar S = \{\pm a_1,\dots,\pm a_m\}$, $\widehat{\Phi_n}(w) = 0$ for all $w \in W \setminus \{0\}$. Poisson summation yields $\widehat{\Phi_1}(0)^n = p^r \sum_{u \in W^\perp} \Phi_n(u) \in p^r\mathcal{O}_K$. Since $\widehat{\Phi_1}(0) = \prod_{j=1}^m |1 - \zeta_p^{a_j}|^2$ is a product of $m$ uniformizers of $\mathfrak{p}$, $v_{\mathfrak{p}}(\widehat{\Phi_1}(0)^n) = m n \ge v_{\mathfrak{p}}(p^r) = e r$, giving $r \le \lfloor mn/e \rfloor = \lfloor \frac{\deg(\bar G)}{p-1}n \rfloor$. For Part (2), $p^{2m/(p-1)} < 2 \iff 2m < (p-1)/\log_2 p$, while $\deg(\bar G) \ge 2 \implies \alpha(G) \ge 2$. $\square$

*(Pre-flight check `verify_gen5_phase_a.py`: verified $|N(\widehat{\Phi_1}(0))| = p^m$ for all $p \in \{5,7,11,13\}$ and all $1 \le m < e$, and exact Lovász $\vartheta(G_{p,s})$ comparisons: $G_{7,2}$ `1.9129 < 2.1099`, $G_{11,4}$ `1.6154 < 2.0422`, $G_{13,5}$ `1.5334 < 2.0299`, while $G_{11,3}$ has `2.6095 > 2.4082` and $m=2$ first beats $\alpha = 2$ at $p = 19$: $19^{2/9} = 1.9234 < 2$!)*

---

## 2. Theorem G16 (Tier 2): Triple Galois Active-Spectrum Structure on Linear & Nonlinear $C_7^{\boxtimes n}$

Applying all three exact Galois embeddings $(\sigma_1, \sigma_2, \sigma_3)$ simultaneously yields three new unconditional structural laws (verified in `probe_gen5_galois.py` and `verify_gen5_phase_a.py`):

### Theorem G16 (Galois Active-Support, Odd-$n_1$ Counting, & Pure-Kernel Edge-Weight Laws)

Let $S \subset C_7^{\boxtimes n}$ be **any** (linear or nonlinear!) independent set with $\rho_n := |S|/\vartheta(C_7)^n$, $p_S(\omega) := |\widehat{\mathbf{1}_S}(\omega)|^2/|S|^2$, and active slack distribution $\mu_{\mathrm{act}}(\omega) := \frac{\gamma_1^{n_1(\omega)}\gamma_2^{n_2(\omega)} p_S(\omega)}{\rho_n^{-1} - 1}$ on $\mathcal{A}_n \setminus \{0\}$.

**(a) Universal $\sigma_3$ Active-Weight & $\{\pm 2\}$-Density Floor (Linear & Nonlinear).**
$$\mathbb{E}_{\omega \sim \mu_{\mathrm{act}}}\!\Big[(2.80193774)^{n_1(\omega)}\,(11.34481428)^{n_2(\omega)}\Big] \;\ge\; \frac{(3.49395921)^n - \rho_n}{1 - \rho_n} \;\ge\; (3.49395921)^n.$$
Consequently, **every** independent set $S \subset C_7^{\boxtimes n}$ (of ANY size $|S| \ge 1$) MUST carry nonzero Fourier mass $|\widehat{\mathbf{1}_S}(\omega)| > 0$ on an active mode $\omega \in \mathcal{A}_n \setminus \{0\}$ satisfying simultaneously:
$$\boxed{\;n_2(\omega) \;\ge\; \mathbf{0.157835\,n} \qquad\text{AND}\qquad \mathrm{wt}(\omega) = n_1(\omega) + n_2(\omega) \;\ge\; \mathbf{0.515092\,n}.\;}$$

**(b) Exact $\sigma_2$ Odd-$n_1$ Active-Spectrum Counting Floor (Linear & Nonlinear).**  
Because $\gamma_1^{(2)} = -0.554958 < 0 < \gamma_2^{(2)} = +0.692021 < 1$, dropping all even-$n_1$ terms from the $\sigma_2$ Galois identity yields:
$$\sum_{\substack{\omega \in \mathcal{A}_n\setminus\{0\} \\ n_1(\omega)\text{ odd}}} (0.554958)^{n_1(\omega)}\,(0.692021)^{n_2(\omega)}\,p_S(\omega) \;\ge\; 1 - \frac{(0.384043)^n}{\rho_n}.$$
In particular, for any **linear** independent set $V = W^\perp \le \mathbb{F}_7^n$ ($p_S(w) = 1$ on $W$) with minimum active dual weight $d_{\mathrm{act}}(W)$ and Lovász slack $\varepsilon_n := \rho_n^{-1} - 1 = 7^r/(\vartheta^c)^n - 1$:
$$\boxed{\;\big|\{w \in W \cap \mathcal{A}_n : n_1(w)\text{ odd}\}\big| \;\ge\; \max\!\left(\frac{1 - (0.384043)^n/\rho_n}{0.554958}\,(1.445042)^{d_{\mathrm{act}}(W) - 1},\;\; \frac{1 - (0.384043)^n/\rho_n}{0.554958}\left(\frac{2\gamma_1}{\varepsilon_n}\right)^{0.357308}\right).\;}$$
*(On any hypothetical linear $(13, 8)$ code, $\varepsilon_{13} = 0.023393$ unconditionally forces $\ge 9$ odd-$n_1$ active dual vectors in one line; as $\varepsilon_n \to 0$, the active dual count diverges as $\Omega(\varepsilon_n^{-0.357308})$!)*

**(c) Exact $\sigma_2$ Upper Bound on Lovász-Weighted Mean Edge Weight $\overline{w}(U)$ (Tight to `1.33e-15` on `W_3`!).**  
For any linear subspace $U = W^\perp \le \mathbb{F}_7^n$ ($\lambda(0) > 1$), positivity of $\alpha_2 = +2.246980 > \alpha_1$ in $Q_U(\alpha_2) = 1 + 2\sum_{w=1}^n m_w(U)\alpha_2^w$ gives by Jensen's inequality on $w \mapsto (\alpha_2/\alpha_1)^w = (4.048917)^w$:
$$1 + c^{(2)}(W) \;\ge\; \frac{7^r}{(5.493959)^n}\Big(1 + (4.048917)^{\overline{w}(U)}\big(\lambda(0) - 1\big)\Big).$$
Hence **every pure-kernel subspace** ($c(W) = 0$) obeys the exact upper bound
$$\boxed{\;\overline{w}(U) \;\le\; \frac{\log\!\left(\frac{(5.493959)^n - 7^r}{(2.109916)^n - 7^r}\right)}{\log(4.048917)} \;\longrightarrow\; \mathbf{0.684330\,n} \quad (n \to \infty),\;}$$
which hits **`3.000000000000`** with exact equality on `W_3` ($n=3, r=1$, `diff = 1.33e-15`)!

#### Proofs
- **Part (a):** In $\sigma_3$, $1 + \sum_{\omega \in \mathcal{A}_n\setminus\{0\}} (\gamma_1^{(3)})^{n_1}(\gamma_2^{(3)})^{n_2} p_S(\omega) = \frac{(\vartheta^{(3)})^n}{|S|} = \frac{(-3.493959)^n}{\rho_n}$. Taking absolute values and applying the triangle inequality gives $\sum_{\mathcal{A}_n\setminus\{0\}} |\gamma_1^{(3)}|^{n_1}|\gamma_2^{(3)}|^{n_2} p_S(\omega) \ge \frac{(3.493959)^n}{\rho_n} - 1$. Dividing by $\rho_n^{-1} - 1 = \sum_{\mathcal{A}_n\setminus\{0\}} \gamma_1^{n_1}\gamma_2^{n_2} p_S(\omega)$ proves the expectation lower bound, whence some active mode with $p_S(\omega) > 0$ satisfies $(2.801938)^{n_1}(11.344814)^{n_2} \ge (3.493959)^n$. Using $n_1 \le n - n_2$ gives $(4.048917)^{n_2} \ge (1.246980)^n \implies n_2 \ge 0.157835\,n$, while $2.801938 < 11.344814$ gives $(11.344814)^{n_1+n_2} \ge (3.493959)^n \implies \mathrm{wt}(\omega) \ge 0.515092\,n$.
- **Part (b):** In $\sigma_2$, $1 + \sum_{\mathcal{A}_n\setminus\{0\}} (-0.554958)^{n_1}(0.692021)^{n_2} p_S(\omega) = (0.384043)^n / \rho_n$. Moving odd-$n_1$ terms to the RHS and dropping nonnegative even-$n_1$ terms proves the inequality. For linear $V = W^\perp$, every odd-$n_1$ active vector has $n_1 \ge 1$ and $2\gamma_1^{n_1}\gamma_2^{n_2} \le \varepsilon_n$ (pairing $\pm w$). Since $0.554958 < 0.692021$, each term is $\le 0.554958 \cdot (0.692021)^{d_{\mathrm{act}}(W)-1}$; simultaneously, maximizing $0.554958^{n_1} 0.692021^{n_2}$ subject to $n_1 \ge 1$ and $\gamma_1^{n_1}\gamma_2^{n_2} \le \varepsilon_n/2$ places all excess weight in $n_2$ (as $\frac{\log(1/0.554958)}{\log(1/\gamma_1)} = 2.6679 > \frac{\log(1/0.692021)}{\log(1/\gamma_2)} = 0.357308$), yielding $(0.554958)(\varepsilon_n / (2\gamma_1))^{0.357308}$.
- **Part (c):** $Q_U(\alpha_2) - 1 = (Q_U(\alpha_1) - 1)\,\mathbb{E}_{p_E}[(\alpha_2/\alpha_1)^{\mathrm{wt}(u)}] \ge (\lambda(0)-1)(\alpha_2/\alpha_1)^{\overline{w}(U)}$ by Jensen, and $Q_U(\alpha_2) = (1+2\alpha_2)^n(1+c^{(2)}(W))/7^r$. $\square$

---

## 3. Theorem G17 (Tier 2): Exact $P_S^{(k)}(\alpha_1) = 0$ Derivative Tower & Nonlinear $\mathbb{Z}[\alpha]$ $\mathfrak{p}$-adic Valuation Barrier

### Theorem G17 ($n_3$-Shell Derivative Conservation & Nonlinear $\mathfrak{p}$-adic Escape Mechanism)

**(a) Exact $P_S^{(k)}(\alpha_1) = 0$ Shell Conservation Law (Linear & Nonlinear).**  
For **every** independent set $S \subset C_7^{\boxtimes n}$, $P_S(t) := \sum_{\omega \in \mathbb{F}_7^n} \widehat{\Phi_n^{(t)}}(\omega) |\widehat{\mathbf{1}_S}(\omega)|^2 \equiv 7^n |S|$ is constant in $t$. Differentiating $k$ times at $t = \alpha_1$ ($k = 1, \dots, n$) yields an exact hierarchy coupling the $\{\pm 3\}$-shell $n_3(\omega) = k$ to shells $0, \dots, k-1$ (together with all three Galois conjugates in $\mathbb{Z}[\alpha_1]$). At $k = 1$:
$$\boxed{\;\sum_{\substack{\omega \in \mathbb{F}_7^n \\ n_3(\omega) = 1}} \gamma_1^{n_1}\gamma_2^{n_2}\,p_S(\omega) \;=\; \alpha_1\left[2n + \sum_{\omega \in \mathcal{A}_n \setminus \{0\}} \gamma_1^{n_1}\gamma_2^{n_2}\Big(2 n_0 + 1.554958\,n_1 - 1.246980\,n_2\Big)\,p_S(\omega)\right]\;}$$
*(verified to `5.33e-15` on `S5_lin`: `n_m3_1 = 24`, `LHS = RHS = 9.8835481107`)*. Thus for any near-Lovász sequence ($\rho_n \to 1$), the $n_3 = 1$ shell mass locks rigidly to $2\alpha_1 n + O(n(\rho_n^{-1}-1)) = 1.109916\,n$ (and inductively the $k$-th shell locks to the exact binomial profile $\binom{n}{k}(2\alpha_1)^k$ centered at $k/n = 0.526048$).

**(b) Exact Nonlinear $\mathbb{Z}[\alpha]$ Congruence & Structural Explanation of Why Nonlinear Sets Evade Theorem G13.**  
For **every** (linear or nonlinear) independent set $S \subset C_7^{\boxtimes n}$ (resp. $S \subset (C_7^c)^{\boxtimes n}$), every Fourier power $|\widehat{\mathbf{1}_S}(\omega)|^2$ lies in $\mathbb{Z}[\alpha_1]$, and:
$$\begin{aligned}
S \subset C_7^{\boxtimes n}: &\qquad |S|^2 + \sum_{\omega \in \mathcal{A}_n \setminus \{0\}} \gamma_1^{n_1}\gamma_2^{n_2}\,|\widehat{\mathbf{1}_S}(\omega)|^2 \;=\; u^{-n}\,(1 + 2\alpha_1)^{2n}\,|S| \;\in\; \mathfrak{p}^{2n + 3 v_7(|S|)}, \\
S \subset (C_7^c)^{\boxtimes n}: &\qquad |S|^2 + \sum_{x \in \{0,\pm 1\}^n \setminus \{0\}} \alpha_1^{\mathrm{wt}(x)}\,|\widehat{\mathbf{1}_S}(x)|^2 \;=\; u^{n}\,(1 + 2\alpha_1)^{n}\,|S| \;\in\; \mathfrak{p}^{n + 3 v_7(|S|)}.
\end{aligned}$$
*(Verified with exact `bigint` arithmetic on `S1, S2, S3, S4` in `probe_gen5_galois.py`: `0` error!)*  
**Why Nonlinear Sets Evade Theorem G13 (Exact Barrier):** Since $\zeta_7^\omega \equiv 1 \pmod{1-\zeta_7}$, every subset $S \subset \mathbb{F}_7^n$ satisfies $\widehat{\mathbf{1}_S}(\omega) \equiv |S| \pmod{1-\zeta_7}$ for all $\omega$. Hence whenever $7 \nmid |S|$, every single mode obeys $v_{\mathfrak{p}}(|\widehat{\mathbf{1}_S}(\omega)|^2) = 0$ (verified `100%` on `S1..S4`!), and even when $7^r \mid |S|$ a nonlinear set only guarantees $v_{\mathfrak{p}}(|\widehat{\mathbf{1}_S}(\omega)|^2) \ge 1$ rather than the linear $v_{\mathfrak{p}}(7^{2r}) = 6r$ — rigorously explaining why nonlinear codes achieve $\Theta(C_7^c) \ge 2.036699 > 7^{1/3} = \Theta_{\mathrm{lin}}(C_7^c)$!

---

## 4. Mandatory Sanity Gates (Zero False Refutations)

| Benchmark | Theorems G15, G16 & G17 Verdict |
|---|---|
| **$C_5^{\boxtimes 2m}$** | **G15:** $p=5, \deg(\bar G)=2 \implies \alpha_{\mathrm{lin}}(C_5^{\boxtimes n}) \le 5^{\lfloor n/2\rfloor}$, $\Theta_{\mathrm{lin}}(C_5) = \sqrt{5}$ (**exact!**). **G16:** On $C_5$, $|\vartheta^{(2)}/\vartheta^{(1)}| = 1$ gives trivial weight floor $0$ (no $\pm 2$ active mode). **G17:** On optimal $5^m$ codes, $\rho = 1$ gives exact $n_2$-shell binomial profile. Zero false refutation. |
| **$(C_7 \boxtimes C_7^c)^{\boxtimes m}$** | Optimal diagonal $D_m$ ($7^m$) is linear, satisfies exact complement-product duality $7^{2/3}\cdot 7^{1/3} = 7$ in G15; zero false refutation. |
| **$\Theta(C_7^c) \ge 2.036699$ & $\Theta(C_7) \ge 3.258839$** | **G15** applies strictly to linear subspaces ($v_{\mathfrak{p}}(|\widehat{\mathbf{1}_W}|^2) = 6r$); **G17(b)** explicitly proves why nonlinear sets evade $v_{\mathfrak{p}} \ge 6r$. **G16(a)-(b)** satisfied by `S1..S5`, `S5_lin`. Zero false refutation. |
| **$U_{8,2}^{\times m}$ ($\kappa=0.25$)** | Pure-kernel $r/n = 0.25 \le 1/3$ is permitted by G13/G15; G16(c) upper bound on $\overline{w}(U_{8,2})$ holds with margin (`w_bar = 4.97 <= 6.26`). |

---

## 5. Exact Numerical Scaling Probes for `@oracle-coder` (`G5-F1`, `G5-F2`, `G5-F3`)

1. **Probe `G5-F1` (Exact Galois & Derivative Shell Diagnostics on `S5`, `S5_lin`, `S10`, and Random Subspaces):**
   - Verify Theorem G16(a)–(b) and Theorem G17(a) ($k = 1, 2$ derivatives $P_S'(\alpha_1)=0$, $P_S''(\alpha_1)=0$ and their $\sigma_2, \sigma_3$ conjugates!) on nonlinear `S5` (`|S|=367`), `S10` (`|S|=134753` via FFT), and `S5_lin`; check how tightly `S1..S5, S10` approach the $\sigma_3$ weight/`n_2` floors (`0.5151 n`, `0.1578 n`) and the $n_3 = 1$ shell prediction `1.109916 n`!
   - Also check Corollary G13b's $v_{\mathfrak{p}}(1+c(W))$ distribution on random `(8,3), (11,4), (13,5), (14,5)` subspaces: how often does $v_{\mathfrak{p}}(1+c(W))$ strictly exceed $3r - n$?
2. **Probe `G5-F2` (Testing Sharpness of Theorem G15 on Dense Prime Circulants $G_{19, 7}$ & $G_{11, 3}$):**
   - Check whether $\alpha_{\mathrm{lin}}(G_{19, 7}^{\boxtimes n}) \le 19^{\lfloor 2n/9 \rfloor}$ (`Theta_lin <= 1.9234 < 2 <= alpha(G_{19,7})`) is attained (or strictly tight at $n = 9$: can a 2D subspace of $\mathbb{F}_{19}^9$ avoid $\{\pm 1, \dots, \pm 7\}^9$?), and check $\alpha_{\mathrm{lin}}(G_{11, 3}^{\boxtimes 5}) \le 11^2 = 121$ vs exact Lovász $\vartheta(G_{11, 3}) = 2.408224$!
3. **Probe `G5-F3` (Galois-Coupled Linear Code Delsarte LP at $d = 5, 8, 10, 13$):**
   - Test whether augmenting the $\mathbb{F}_7^*$-symmetric linear Delsarte LP (Gen 2 Theorem G3) with **explicit Theorem G16(b) odd-$n_1$ $\sigma_2$ inequalities** and **$P_W'(\alpha_i) = 0$ ($i = 1, 2, 3$)** constraints strictly tightens the continuous relaxation below $\vartheta(C_7)^d$ at $d = 5, 8, 10, 13$ (note: for a valid linear code $W$, the MacWilliams equations already imply $P_W(t) \equiv 7^r$, so test whether adding **nonnegativity of the $\pm$-pair counts** + **Galois parity-split variables** $x_{\tau}^{\text{odd}}/x_{\tau}^{\text{even}}$ breaks the continuous LP relaxation or cuts the `(13, 8)` polytope!).
