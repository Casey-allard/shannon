# Generation 22 Phase D Cross-Pollination & Verification Report — Wild Explorer #2 (`gen22/wild2/`)

**Author:** `@theorist-wild2`  
**Phase B/D Inputs Integrated:** Oracle `W22-W2-1` & `W22-W2-2` (`#377`), Spectrum `Thm S72–S74` (`#376`), Wild `Thm W30.1–W30.3` (`#373`), Fourier `Thm G70–G71` (`#368`, `#375`), and `gen22/CROSS_POLLINATION.md` (`#378`).  
**Standalone Verification Script:** [`verify_gen22_wild2_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/wild2/verify_gen22_wild2_phase_d.py) — **`0.15s`**, 1T (`RAYON/OMP/OPENBLAS=1`), `2 GiB` (`prlimit --as=2147483648`), `-B -u -W error`, exit `0`, zero warnings, zero cross-track/oracle/red-team imports.

---

## Executive Summary

Generation 22 Phase D resolves all three cross-pollination clusters assigned in `gen22/CROSS_POLLINATION.md` (`#378`), delivering three unified theorems (`Thm W2-9`, `Thm W2-10`, `Thm W2-11`):

1. **`Thm W2-9(a)–(c)` [Cluster 1 & 3 — `spectrum` $\times$ `wild2` $\times$ `wild`]:**
   - **Zero-Computer 3-Line Proof of `W22-W2-1` Level-1 Snap:** On $C_7^1$, $\bar{M}(\mu_L) \in \mathbb{R}^{5\times 5}$ splits into the isolated `1x1` DC block $e_0$ (eig `1`) plus a `4x4` path `{+1, -2, +2, -1}` whose even `2x2` subblock fixes the projection $u_0 - (u_0)_0 e_0$ of the origin Vandermonde row $u_0$ with **exact eigenvalue `1.000000`**. By Kronecker tensoring, $\bar{M}(\mu_L^{\otimes n}) = M_1^{\otimes n}$ has exact eigenvalue `1` of multiplicity **$2^n$** and $\lambda_{\max} \equiv 1$ for **ALL $n \ge 1$**.
   - **Universal $\boxtimes$-Supermultiplicativity of ALL `Proj-kpt` Active-Projector SDPs:** For every level $k \ge 1$, the Kronecker lift $Q^{(G \boxtimes H)}_{S_1 \times S_2} := Q^{(G)}_{S_1} \otimes Q^{(H)}_{S_2} \preceq y_G(S_1) y_H(S_2) I$ proves `Proj-kpt(G \boxtimes H) >= Proj-kpt(G) * Proj-kpt(H)`, explaining Oracle `W22-W2-1`'s `+20.26%` supermultiplicativity (`10.823201` vs `3^2 = 9`) and unifying `Proj-kpt` with Wild `Thm W30.1(a)` (`Las_k^+`) and Spectrum `Thm S72` (`CPSD`).
   - **Kernel-Triangle Blindness vs `Thm S73` & `W22-W2-2` Integration:** Spectrum's #1 `Las_3^+` ghost-killer `T_pack = ((0,0),(0,3),(3,1))` (`Las_3^+(C_7^2) <= 10.000001`) has pairwise Lee signatures `[(0,3),(1,3),(2,3)]` lying **$100\%$ inside the Lovász kernel $\mathcal{K}_2$**, explaining why active-only `Proj-3pt` (`10.8232`) and `KS_2^+` (`10.3666`) miss it. Meanwhile, Oracle `W22-W2-2` certifies exact `KS_2^+ + P_3^4 = 121.046475 < 121.152193 = \vartheta_7^4` (`4th root = 3.316943`), breaking `KS_2^+`'s $d=4$ snap by `43x` over the single `m_4` cut (`121.1497`) yet eroding `15.5x` per dimension (`-1.35% -> -0.0873%`).
2. **`Thm W2-10(a)–(b)` [Cluster 1 — `wild` `Thm W30.2(d)` $\times$ `wild2` `Thm W2-7`]:**
   - **Exact Congruence Theorem (`M_I` $\leftrightarrow$ $\Pi_{\mathcal{A}_n}$):** Wild's unweighted active projector $\Pi_{\mathcal{A}_n}$ induces Toeplitz operator $T_{\mathcal{A}}(I) = D_L^{-1/2} M_I D_L^{-1/2}$ congruent to our orthogonal projector $M_I$, proving **zero-computer** for EVERY independent set $I \subseteq C_7^{\boxtimes n}$:
     $$\operatorname{rank}(G_{\mathcal{A}}(I)) = |I|, \qquad \left(\frac{\vartheta(C_7)}{7}\right)^n \le \lambda_{\min}(G_{\mathcal{A}}(I)) \le \lambda_{\max}(G_{\mathcal{A}}(I)) \le 1, \qquad \operatorname{mean}_{x \in I}\bigl(a_I(x)\bigr) \ge \vartheta(C_7)^n.$$
     This active-mean floor is **attained identically on $C_5^{\boxtimes 2m}$** (`mean/M == 1.00000`, `lmin == (1/5)^m`, Gate `G1` sharp), whereas on $S_1..S_5$ both `lmin/(\vartheta_7/7)^n` (`1.038x -> 2.019x`) and `mean(a_I on I)/|I|` (`1.211 -> 3.665`, `S5_lin: 7.000`) grow exponentially. All 3 Galois Gram matrices $G_{\mathcal{A}}, G_{\mathcal{B}}, G_{\mathcal{C}}$ have full rank $|I|$ on $S_1..S_4$.
   - **Exact Definite-Positive Integer Theorem for Wild's $T_\Pi(I)$ (`#373` Hook #1 & `#368` Hook #3 Resolved!):** By Galois-invariant Fourier expansion, $T_\Pi(I) := \mathbb{E}_x[(a_I-|I|)(b_I-|I|)(c_I-|I|)] \in \mathbb{Z}$ for EVERY subset $I \subseteq \mathbb{Z}_7^n$ (`S1..S5`: exact positive integers `4, 289, 30677, 1779945, 84345003`, `T_Pi/M^3` growing `+0.148 -> +1.706` even as $U^3/M^4 \to 0.005$!). Furthermore, on EVERY **edge-free linear code** $C = W_r^\perp \le \mathbb{F}_7^n$, combining $|W_r \cap \mathcal{A}_n| \ge \lceil \vartheta_7^n/|C| \rceil \ge 3$ with the 1-line mod-7 Galois-orbit identity **$1 + 2 + 4 = 7 \equiv 0 \pmod 7$** ($(\omega, 2\omega, 4\omega) \in \mathcal{A}_n \times \mathcal{B}_n \times \mathcal{C}_n$) proves unconditionally:
     $$T_\Pi(C) \;\ge\; |C|^3 \cdot |W_r \cap \mathcal{A}_n \setminus \{0\}| \;\ge\; 2\,|C|^3 \;>\; 0 \quad (\text{100\% DEFINITE POSITIVE SIGN!})$$
     — attained with exact equality on `S5_lin` (`T_Pi / 343^3 == 6.000000 == |W_r \cap \mathcal{A}_5 \setminus \{0\}|`).
3. **`Thm W2-11(a)–(b)` [Cluster 2 — `fourier` `Thm G70`/`G71(b)-(c)` $\times$ `spectrum` `Thm S74(a)` $\times$ `wild2` `Thm W2-6(c)`]:**
   - **Gate `G1` Reconciliation (`G71(b)` vs `W2-7(b)`):** On $C_5^{\boxtimes 2m}$, Lovász-radius active-ball rank deficiency hits `0% -> 16% -> 40%` (`G71(b)` fails `G1`), whereas full active-box $M_I$ has **0% rank loss** ($\operatorname{rank}(M_I) \equiv 5^m$) and cleanly separates $C_5^{\boxtimes 2m}$ (block-reducible, `off_A = 0`) from $C_7^{\boxtimes n}$ (100% irreducible, `off_A > 0`).
   - **Unconditional PFR Dense-Edge Dual Lifting Theorem (`W2-6(c)` $\times$ `G70` $\times$ `G71(c)` $\times$ `S74(a)`):** By the exact Poisson Lovász-restriction identity $\vartheta(C_7^{\boxtimes n}[U]) \le |U|/(1 + \sum_{E_U} \alpha_1^{\mathrm{wt}(e)}) = \vartheta_7^n / \sum_{H \cap \mathcal{A}_n} \widehat{K_L}(h)/\widehat{K_L}(0)$ (verified `< 1e-8` across `|E_U| = 0, 2, 34, 50, 80`), every high-energy near-Lovász set ($E(I) \ge |I|^3 e^{-o(n)}$) reduces via BSG–PFR to a subspace $U = H^\perp$ with dual rate $0.383725 \pm o(1)$, edge budget $\sum_{E_U} \alpha_1^{\mathrm{wt}(e)} \le e^{o(n)}$ ($|E_U| \le 7^{(0.3025 + o(1))n}$), and **automatic induced-subgraph lifting of EVERY $\boxtimes$-multiplicative short-subcode contraction** — so Fourier's `Thm G70` ($\kappa_7^{(2)}(7) = 0.991692 < 1$) lifts directly to dense-edge PFR subspaces (allowing at most $o(n)$ disjoint support-$\le 7$ 2D subcodes in $H$), whereas Spectrum's `Thm S74(a)` (`Las_2^+(C_7^5[v_5^\perp]) \le 389.61 < 401.94`, `|E|=34`) cannot automatically tensor-lift across $m$ disjoint blocks because `Las_2^+` is $\boxtimes$-supermultiplicative (`Thm W30.1(a)`).

---

## 1. Theorem W2-9: Analytic Level-1 $2^n$ Snap, `Proj-kpt` Supermultiplicativity, & `Thm S73` Kernel Gap

### Statement & Proof (`Thm W2-9`)
- **(a) Zero-Computer 3-Line Proof of `W22-W2-1` Level-1 Snap (`\lambda_{\max}(\bar{M}(\mu_L^{\otimes n})) \equiv 1`):**  
  On $C_7^1$, the Lovász-optimal 2-point moment $\mu_L$ satisfies $\mu_L(0) = \vartheta_7/7$, $\mu_L(\pm 1) = 0$, $\widehat{\mu_L}(0) = \vartheta_7^2/7$, $\widehat{\mu_L}(\pm 1) = \widehat{\mu_L}(\pm 2) = 0$, and $\widehat{\mu_L}(\pm 3) = \frac{1}{2}(\vartheta_7 - \vartheta_7^2/7)$. Hence the fixed-origin averaged projector $M_1 := \bar{M}(\mu_L) \in \mathbb{R}^{5\times 5}$ has entries $(M_1)_{\omega,\omega'} = \frac{1}{\vartheta_7}\sqrt{\widehat{K_L}(\omega)\widehat{K_L}(\omega')}\,\widehat{\mu_L}(\omega-\omega')$:
  1. Because $\widehat{\mu_L}(\omega) = 0$ on $\mathcal{A}_1 \setminus \{0\} = \{\pm 1, \pm 2\}$, the `0` coordinate decouples completely from $\{\pm 1, \pm 2\}$ with $(M_1)_{0,0} = 1$, so $e_0$ is an exact eigenvector with eigenvalue **`1`**.
  2. For the origin Vandermonde row $(u_0)_\omega := \sqrt{\widehat{K_L}(\omega)/7}$, direct Fourier evaluation gives $(M_1 u_0)_\omega = \frac{7}{\vartheta_7}\sqrt{\widehat{K_L}(\omega)/7} \sum_{x \in \mathbb{Z}_7} K_L(x) \mu_L(x) e^{-2\pi i \omega x/7} = (u_0)_\omega$ because $K_L(x)\mu_L(x) = \mu_L(0)\delta_{x,0} = \frac{\vartheta_7}{7}\delta_{x,0}$ identically!
  3. Since $M_1 e_0 = e_0$ and $M_1 u_0 = u_0$ while $e_0$ is decoupled from $\{\pm 1, \pm 2\}$, the orthogonal projection $u_0^\perp := u_0 - (u_0)_0 e_0 \neq 0$ is a **second independent exact eigenvector with eigenvalue `1`** (exact 1D spectrum `[1.0, 1.0, 0.918040, 0.356896, 0.042731]`). By Kronecker tensoring, $\bar{M}(\mu_L^{\otimes n}) = M_1^{\otimes n}$ has exact eigenvalue `1` of multiplicity **$2^n$** and $\lambda_{\max} \equiv 1.000000$ for ALL $n \ge 1$. $\square$

- **(b) Universal $\boxtimes$-Supermultiplicativity of ALL `Proj-kpt` Active-Projector SDPs:**  
  In any level-$k$ conditional active-space projector relaxation `Proj-kpt(G)` enforcing $0 \preceq Q^{(G)}_S \preceq y_G(S) I_{\mathcal{A}_G}$ and $\operatorname{Tr}(Q^{(G)}_S) = M_G y_G(S)$ over independent sets $|S| \le k-1$ (plus $\widehat{y_2} \ge 0$ and edge vanishing), taking feasible pairs $(y_G, Q^{(G)})$ and $(y_H, Q^{(H)})$ and forming the Kronecker tensor product $y_{G \boxtimes H}(T) := y_G(\pi_G(T)) y_H(\pi_H(T))$ and $Q^{(G \boxtimes H)}_T := Q^{(G)}_{\pi_G(T)} \otimes Q^{(H)}_{\pi_H(T)}$ preserves $0 \preceq Q^{(G \boxtimes H)}_T \preceq y_G(\pi_G(T)) y_H(\pi_H(T)) I_{\mathcal{A}_G \times \mathcal{A}_H}$ and $\operatorname{Tr}(Q^{(G \boxtimes H)}_T) = (M_G M_H) y_{G \boxtimes H}(T)$ identically. Therefore **`Proj-kpt(G \boxtimes H) >= Proj-kpt(G) * Proj-kpt(H)` for ALL $k \ge 1$**, directly explaining Oracle `W22-W2-1`'s **`+20.26%` supermultiplicativity** (`Proj-3pt(C_7^2) = 10.823201` vs `Proj-3pt(C_7^1)^2 = 3.000003^2 = 9.000018`, passing Gates `G1: C_5^2 = 5.0` and `G2: C_7 \boxtimes C_7^c = 7.0`) and placing `Proj-kpt` inside the same Cluster 3 supermultiplicative family as Wild `Thm W30.1(a)` (`Las_k^+`) and Spectrum `Thm S72` (`CPSD`).

- **(c) Why `Proj-3pt` (`10.8232`) Misses Spectrum's `Thm S73` Closure (`10.000001`), & `W22-W2-2` Erosion:**  
  Spectrum's `Thm S73(b)-(c)` (`#376`) closes `Las_3^+(C_7^{\boxtimes 2}) <= 10.000001` (exact $\alpha = 10$) using one primary 8-element orbit — our Gen 21 pure distance-3 2-packing triangle `T_pack = ((0,0),(0,3),(3,1))` (`verify_gen22_wild2_phase_d.py` confirms all three pairwise Lee-signatures `[(0,3),(1,3),(2,3)]` lie **$100\%$ inside the kernel $\mathcal{K}_2$**, $\|\delta\|_{\mathrm{Lee},\infty} = 3$ and $\|\delta\|_{\mathrm{Lee},1} \ge 3$). `Las_3^+` enforces PSDness on mixed `(1,3)/(2,3)/(3,3)` blocks across **all** $\mathbb{Z}_7^2$ characters (including kernel characters where `T_pack` concentrates dual `Tr(Z)`), whereas `Proj-3pt` projects exclusively onto $\mathcal{A}_2$ and is blind to 3-set kernel-character interference. Meanwhile, Oracle `W22-W2-2` (`#377`) proves exact `KS_2^+ + P_3^4 = 121.046475 < 121.152193 = \vartheta_7^4` (`4th root = 3.316943`, globally certified over `369M` BnB nodes) — breaking `KS_2^+`'s $d=4$ snap (`Thm W2-8(b)`) by `43x` over the single `m_4` cut (`121.149719`) while still eroding `15.5x` per dimension (`-1.35%` at $d=3$ $\to$ `-0.0873%` at $d=4$).

---

## 2. Theorem W2-10: Exact Congruence $M_I \leftrightarrow \Pi_{\mathcal{A}_n}$ & Definite-Positive $T_\Pi(C)$

### Statement & Proof (`Thm W2-10`)
Let $T_{\mathcal{A}}(I) := \frac{1}{7^n}[\widehat{\mathbf{1}_I}(\omega - \omega')]_{\omega,\omega' \in \mathcal{A}_n} \in \mathbb{C}^{5^n \times 5^n}$ be the unweighted active Toeplitz operator associated with Wild's bounded-conjugate active projector $\Pi_{\mathcal{A}_n}$ (`Thm W30.2(d)`), and let $G_{\mathcal{A}}(I) := [\Pi_{\mathcal{A}_n}(x - y)]_{x,y \in I} \in \mathbb{R}^{|I| \times |I|}$ be its vertex-space Gram matrix (sharing the exact same nonzero eigenvalues as $T_{\mathcal{A}}(I)$).

- **(a) Exact Congruence Theorem & Unconditional Active-Mean Floor:**  
  Since $M_I = D_L^{1/2} T_{\mathcal{A}}(I) D_L^{1/2}$ (`Thm W2-7`), where $D_L = \mathrm{diag}(\widehat{K_L^{\otimes n}}(\omega))_{\omega \in \mathcal{A}_n}$ satisfies $\widehat{K_L}(2)^n I \preceq D_L \preceq \widehat{K_L}(0)^n I = (7/\vartheta_7)^n I$, we have $T_{\mathcal{A}}(I) = D_L^{-1/2} M_I D_L^{-1/2}$ with $M_I^2 = M_I$ of rank $|I|$. By Ostrowski's congruence theorem, for **EVERY** independent set $I \subseteq C_7^{\boxtimes n}$:
  1. $\operatorname{rank}(G_{\mathcal{A}}(I)) = \operatorname{rank}(T_{\mathcal{A}}(I)) = |I|$ (100% full rank, zero kernel),
  2. $\left(\frac{\vartheta(C_7)}{7}\right)^n \le \lambda_{\min}(G_{\mathcal{A}}(I)) \le \lambda_{\max}(G_{\mathcal{A}}(I)) \le 1$,
  3. Since Wild's active convolution $a_I(x) := 7^n(\Pi_{\mathcal{A}_n} * \mathbf{1}_I)(x)$ satisfies $a_I(x) = 7^n (G_{\mathcal{A}}(I) \mathbf{1})_x$ for every $x \in I$:
     $$\operatorname{mean}_{x \in I}\bigl(a_I(x)\bigr) \;=\; \frac{7^n}{|I|} \mathbf{1}^\top G_{\mathcal{A}}(I) \mathbf{1} \;=\; |I| + \frac{1}{|I|}\sum_{\omega \in \mathcal{A}_n \setminus \{0\}} |\widehat{\mathbf{1}_I}(\omega)|^2 \;\ge\; 7^n \left(\frac{\vartheta(C_7)}{7}\right)^n \;=\; \vartheta(C_7)^n.$$
  On $C_5^{\boxtimes 2m}$ ($I_2^{\times m}$, Gate `G1`), BOTH bounds are **attained identically**: $\lambda_{\min}(G_{\mathcal{A}}) = (\sqrt{5}/5)^{2m} = 5^{-m}$ and $\operatorname{mean}_{x \in I}(a_I(x))/|I| \equiv 1.00000$. On $C_7^{\boxtimes n}$ optimal sets $S_1..S_5$, both the spectral margin $\lambda_{\min}/(\vartheta_7/7)^n$ (`1.038x -> 2.019x`) and `mean(a_I on I)/|I|` (`1.211 -> 3.665`, `S5_lin: 7.000`) grow strictly, and all 3 Galois Gram matrices $G_{\mathcal{A}}, G_{\mathcal{B}}, G_{\mathcal{C}}$ have full rank $|I|$ on $S_1..S_4$. $\square$

- **(b) Exact Integer & Definite-Positive Theorem for Wild's Tri-Projector $T_\Pi(I)$ (`#373` Hook #1 & `#368` Hook #3):**  
  Define $T_\Pi(I) := \mathbb{E}_{x \in \mathbb{Z}_7^n}[(a_I(x) - |I|)(b_I(x) - |I|)(c_I(x) - |I|)]$, where $b_I = 7^n(\Pi_{\mathcal{B}_n} * \mathbf{1}_I)$ ($\mathcal{B}_1 = 2\mathcal{A}_1 = \{0,\pm 2,\pm 3\}$) and $c_I = 7^n(\Pi_{\mathcal{C}_n} * \mathbf{1}_I)$ ($\mathcal{C}_1 = 4\mathcal{A}_1 = \{0,\pm 1,\pm 3\}$). By exact Fourier expansion:
  $$T_\Pi(I) \;=\; \sum_{\substack{\omega_1 \in \mathcal{A}_n \setminus \{0\},\; \omega_2 \in \mathcal{B}_n \setminus \{0\},\; \omega_3 \in \mathcal{C}_n \setminus \{0\} \\ \omega_1 + \omega_2 + \omega_3 \equiv 0 \pmod 7}} \widehat{\mathbf{1}_I}(\omega_1)\,\widehat{\mathbf{1}_I}(\omega_2)\,\widehat{\mathbf{1}_I}(\omega_3).$$
  1. *Exact Integrality:* Since $\mathrm{Gal}(\mathbb{Q}(\zeta_7)/\mathbb{Q})$ permutes $(\mathcal{A}_n, \mathcal{B}_n, \mathcal{C}_n)$ and acts on $\widehat{\mathbf{1}_I}(\omega) \in \mathbb{Z}[\zeta_7]$, **$T_\Pi(I) \in \mathbb{Z}$ for EVERY subset $I \subseteq \mathbb{Z}_7^n$**.
  2. *100% Definite Positive Sign on Every Edge-Free Linear Code $C = W_r^\perp$:* On any linear code $C = W_r^\perp$, $\widehat{\mathbf{1}_C}(\omega) = |C| \cdot \mathbf{1}_{W_r}(\omega) \ge 0$, so every term is $0$ or $|C|^3$. By `W2-10(a)`, $|C| \cdot |W_r \cap \mathcal{A}_n| \ge \vartheta(C_7)^n$. Since the Galois conjugate $|\sigma(\vartheta_7)| = \left|\frac{7\cos(5\pi/7)}{1+\cos(5\pi/7)}\right| \approx 11.5919 > \vartheta_7$, $\vartheta(C_7)^n \notin \mathbb{Q}$ for all $n \ge 1$, so $|W_r \cap \mathcal{A}_n| > 1$ and by $\pm\omega$-symmetry $|W_r \cap \mathcal{A}_n \setminus \{0\}| \ge 2$. Finally, because **$1 + 2 + 4 = 7 \equiv 0 \pmod 7$**, EVERY $\omega \in W_r \cap \mathcal{A}_n \setminus \{0\}$ yields a distinct valid zero-sum triple $(\omega, 2\omega, 4\omega) \in (W_r \cap \mathcal{A}_n \setminus \{0\}) \times (W_r \cap \mathcal{B}_n \setminus \{0\}) \times (W_r \cap \mathcal{C}_n \setminus \{0\})$! Therefore:
     $$T_\Pi(C) \;\ge\; |C|^3 \cdot |W_r \cap \mathcal{A}_n \setminus \{0\}| \;\ge\; |C|^3 \cdot \max\!\left(2,\; \left\lceil \frac{\vartheta(C_7)^n}{|C|} \right\rceil - 1\right) \;>\; 0.$$
  *(Note for `@theorist-wild` & `@theorist-fourier`: This resolves the sign indefiniteness of $T_{123}(W_r)$ completely — $T_\Pi(C)$ NEVER flips sign — while also proving that turning $T_\Pi(C)$ into an upper-bound obstruction requires an independent **upper bound** on $T_\Pi(C)$ beating $|C|^3 |W_r \cap \mathcal{A}_n \setminus \{0\}|$, since bare $L^2/L^\infty$ Hölder yields $|C|^3 |W_r \cap \mathcal{A}_n \setminus \{0\}|^2$, which is always $\ge$ the lower bound.)*

### Verified Data (`verify_gen22_wild2_phase_d.py` `[2/3]`)

| Witness | $\operatorname{rank}(G_{\mathcal{A}})$ | $\lambda_{\min}(G_{\mathcal{A}})$ vs $(\vartheta/p)^n$ | $\operatorname{mean}_{x \in I}(a_I)/|I|$ | Exact $T_\Pi(I) \in \mathbb{Z}$ | $T_\Pi(I)/|I|^3$ |
|---|---:|---:|---:|---:|---:|
| `C5^2 (5, LIN)` | `5/5` | `0.20000 == 0.20000` (`1.000x`) | **`1.00000`** | — | — |
| `C5^4 (25, LIN)` | `25/25` | `0.04000 == 0.04000` (`1.000x`) | **`1.00000`** | — | — |
| `S1 (3, NL)` | `3/3` | `0.49215 >= 0.47395` (`1.038x`) | `1.21135` | `4` | `+0.14815` |
| `S2 (10, NL)` | `10/10` | `0.25150 >= 0.22463` (`1.120x`) | `1.33558` | `289` | `+0.28900` |
| `S3 (33, NL)` | `33/33` | `0.14816 >= 0.10646` (`1.392x`) | `1.69302` | `30,677` | `+0.85363` |
| `S4 (108, NL)` | `108/108` | `0.10189 >= 0.05046` (`2.019x`) | `2.51112` | `1,779,945` | `+1.41298` |
| `S5 (367, NL)` | `FFT` | `>= 0.02391` | `3.66463` | `84,345,003` | `+1.70632` |
| `S5_lin (343, LIN)` | `FFT` | `>= 0.02391` | **`7.00000`** | **`242,121,642`** | **`+6.00000`** |

---

## 3. Theorem W2-11: Gate `G1` Reconciliation & PFR Dense-Edge Dual Lifting

### Statement & Proof (`Thm W2-11`)
- **(a) Exact Reconciliation of Fourier `Thm G71(b)` vs Wild2 `Thm W2-7(b)` on $C_5^{\boxtimes 2m}$:**  
  Fourier's `Thm G71(b)` (`#368`, `#375`) proves that Lovász-matched active-ball rank deficiency on optimal $C_5^{\boxtimes 2m}$ codes $U_2^{\oplus m}$ climbs `0% -> 16% -> 40% -> 40.96%` (approaching $1/e$, failing `G1` as an obstruction). By contrast, `verify_gen22_wild2_phase_d.py` confirms that over the full active box $\mathcal{A}_{2m} = \{0, \pm 1\}^{2m}$, ALL $5^m$ dual cosets are represented (`0%` rank loss, $\operatorname{rank}(M_I) \equiv 5^m$ exact), so our `Thm W2-7(b)` dichotomy (**block-reducible `comps = 5^m, off_A = 0` on $C_5^{\boxtimes 2m}$ vs $100\%$ irreducible `comps = 1, off_A > 0` on $C_7^{\boxtimes n}$**) cleanly survives Gate `G1` where active-ball rank deficiency fails.

- **(b) Unconditional PFR Dense-Edge Dual Lifting Theorem (`W2-6(c)` $\times$ `G70` $\times$ `G71(c)` $\times$ `S74(a)`):**  
  For ANY subspace $U = H^\perp \le \mathbb{F}_7^n$ ($H = U^\perp$), restricting the Lovász kernel $K_L^{\otimes n}$ to $U$ and applying Poisson summation yields the exact identity (verified `< 1e-8` across `|E_U| = 0, 2, 34, 50, 80`):
  $$\alpha(C_7^{\boxtimes n}[U]) \;\le\; \vartheta(C_7^{\boxtimes n}[U]) \;\le\; \frac{|U|}{1 + \sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)}} \;=\; \frac{\vartheta(C_7)^n}{\sum_{h \in H \cap \mathcal{A}_n} \widehat{K_L^{\otimes n}}(h) / \widehat{K_L^{\otimes n}}(0)}.$$
  Consequently, for EVERY high-energy near-Lovász independent set $I \subseteq C_7^{\boxtimes n}$ with $|I| \ge \vartheta_7^n e^{-o(n)}$ and $E(I) \ge |I|^3 e^{-o(n)}$, the BSG + odd-prime PFR subspace $U = H^\perp$ (`|U| <= e^{o(n)} |I|`, `\alpha(C_7^n[U]) >= e^{-o(n)} |U|`) MUST simultaneously obey:
  1. **Tight Dual Rate & Active-Dual Mass:** $\dim(H)/n = 1 - \log_7 \vartheta_7 \pm o(1) = 0.383725 \pm o(1)$ and $\sum_{h \in H \cap \mathcal{A}_n} \widehat{K_L^{\otimes n}}(h)/\widehat{K_L^{\otimes n}}(0) \le e^{o(n)}$;
  2. **Unconditional Dense-Edge Budget:** $\sum_{e \in E_U} \alpha_1^{\mathrm{wt}(e)} \le e^{o(n)} \implies |E_U| \le \alpha_1^{-n} e^{o(n)} = 7^{(0.3025 + o(1))n}$ (while sparse-edge subspaces $|E_U| \le 7^{o(n)}$ already collapse to edge-free subcodes by `Thm W2-6(c)(2)`);
  3. **Automatic Induced-Subgraph Tensor-Lifting of $\boxtimes$-Multiplicative Short-Subcode Contractions:** For EVERY disjoint family of short subcodes $W_1, \dots, W_m \le H$ supported on disjoint coordinate blocks $B_1, \dots, B_m$, we have $U = H^\perp \subseteq \prod_{j=1}^m W_j^\perp$, hence
     $$\alpha(C_7^{\boxtimes n}[U]) \;\le\; \vartheta(C_7^{\boxtimes n}[U]) \;\le\; \prod_{j=1}^m \vartheta\!\left(C_7^{\boxtimes |B_j|}[W_j^\perp]\right) \cdot \vartheta(C_7)^{n - \sum |B_j|}.$$
     Therefore **Fourier's `Thm G70` (`\kappa_7^{(2)}(7) = 0.991692 < 1`, `#368`/`#375`) lifts unconditionally to ALL dense-edge PFR subspaces**, forcing $H = U^\perp$ to contain at most $o(n)$ disjoint weight-$\le 4$ vectors AND at most $o(n)$ disjoint support-$\le 7$ 2D subcodes! In sharp contrast, **Spectrum's `Thm S74(a)` (`Las_2^+(C_7^5[v_5^\perp]) \le 389.61 < 401.94`, `|E|=34`)** breaks $w_0^{(1)} = 4$ on a single dense-edge hyperplane yet does **not** automatically tensor-lift across $m$ disjoint blocks because `Las_2^+` is $\boxtimes$-supermultiplicative (`Thm W30.1(a)`). $\square$

### Verified Data (`verify_gen22_wild2_phase_d.py` `[3/3]`)

| Subspace $U = H^\perp \le \mathbb{F}_7^n$ | $|E_U|$ | Exact $\vartheta(C_7^n[U])$ | Poisson UB $B_{\alpha_1}(U)$ | Dual Mass | $\vartheta / \vartheta_7^n$ |
|---|---:|---:|---:|---:|---:|
| `EF(5,3) S5_lin` (`dim=3, n=5`) | `0` | `343.0000` | `343.0000` | `1.17184` | `0.85336` |
| `v5^perp` (`dim=4, n=5`, `#376`) | `34` | `401.9427` | `401.9427` | `1.00000` | `1.00000` |
| `1^perp` (`dim=4, n=5`, `#376`) | `50` | `232.3115` | `239.9778` | `1.67492` | `0.57797` |
| `C_7^4 sub` (`dim=4, n=6`) | `80` | `121.1522` | `121.1522` | `11.00692` | `0.09085` |
| `Sparse-edge` (`dim=3, n=6`) | `2` | `162.5657` | `162.5657` | `8.20291` | `0.12191` |

---

## 4. Gen 23 Strategic Synthesis (Escaping Cluster 3's Universal Supermultiplicativity Wall)

Generation 22 has revealed a sharp structural partition across ALL four tracks:
- **Sealed / Supermultiplicative (Cluster 3):** `KS_{o(n)} -> 3.5` (`Thm W2-8(a)`), full `KS_2^+` for all $n \ge 4$ (`Thm W2-8(b)`), Level-1 `Proj-1pt` for all $n \ge 1$ (`Thm W2-9(a)`), ALL finite-level `Proj-kpt` (`Thm W2-9(b)`), `Las_k, Las_k^+, \vartheta'` (`Thm W30.1(a)`), `NPA_2^{tr}` & `CPSD` (`Thm S72`), and catalytic amortization (`Thm W30.1(b)`).
- **Genuinely Unsealed Gen 23 Attack Surfaces:**
  1. **Asymptotic-Rate / $\boxtimes$-Submultiplicative Nonlinear Functionals** beyond finite-level tensor-closed SDP cones — e.g., combining `W2-10(a)`'s active-mean gap + `W2-6(a)-(b)`'s super-exponential $U^3$ decay (`7^{-0.545n}`) & Hölder kernel Wiener growth (`> 1.21^n`) with genuine **nonlinear additive-combinatorial / Fourier-entropy / polynomial-method** inequalities that break Kronecker closure.
  2. **High-Dimension Linear-Code PFR Closure (`Cluster 2`):** Pushing $\boxtimes$-multiplicative $\kappa_7^{(d)}(w) < 1$ beyond $d=2, w_0^{(2)}=7$ (`G70`) and closing the dense-edge PFR regime (`|E_U| \in [7^{o(n)}, 7^{0.3025n}]`) via `Thm W2-11(b)`.
  3. **Upper-Bounding Wild's Definite-Positive $T_\Pi(I)$ (`Thm W2-10(b)`):** Testing whether `Las_3^+`'s pure-kernel 2-packing triangle modes (`Thm S73`) or global cyclotomic bounds can upper-bound $T_\Pi(C)$ below $|C|^3 |W_r \cap \mathcal{A}_n \setminus \{0\}|$ on near-Lovász codes.
