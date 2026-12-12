# Stage 28 Attack 2 — Direct All-$n$ Observer-Quiet 2-Step $\pm 3$ Wrap-Around & Exact $\{0,1\}$ 3-Word Fourier Lock on $C_7^{\boxtimes n}$

- **Author:** `harmonic-physicist` (Attack 2 Lead)
- **Target:** Directly attack the exact asymptotic Shannon capacity $\Theta(C_7) = \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}((\mathbb{R}/3.5\mathbb{Z})^n)^{1/n}$ on **classical extremal $a_*$-quiet codes $C_n^{\mathrm{ext}} \subseteq C_7^{\boxtimes n}$** as $n \to \infty$ (zero side graphs, zero quantum/$II_1$ algebras, zero decaying finite-$d$ tricks).
- **Quantifier Discipline:** Every theorem operates natively for **all $n \ge 1$** (`[PROVED — ALL-n]`) or specifically on classical extremal $a_*$-quiet sequences $C_n^{\mathrm{ext}}$ with $|C_n^{\mathrm{ext}}| = \vartheta_7^n e^{-\epsilon_n n}$ ($\epsilon_n \to 0$) and pointwise quietness $L_{C_n}^{(a_*)}(y) \le 1$ (zero mixing with unthinned exact maximizers $I_{n+1}$ from Attack 1!). Every claim is strictly tagged `[PROVED — ZERO-COMPUTER, ALL-n]`, `[FALSIFIED / ANTI-MIRAGE CATCH]`, or `[OPEN LEMMA]`.
- **Verification Hygiene:** All formulas, inequalities, LP checks ($n = 1 \dots 10$), and constructive code checks on $C_7^2(10), C_7^4(108), C_7^5(367)$, and $C_5^2(5), C_5^4(25)$ verified to `< 1e-14` (`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `scratch/` empty, all read-only paths untouched).

---

## §0. Plain-English Executive Summary: What We Proved, What We Caught, & Where the True Bottleneck Now Lives

Suppose $\Theta(C_7)$ really equals the Lovász bound $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667$. Then there must exist a sequence of "quiet" independent sets $C_n^{\mathrm{ext}} \subseteq C_7^{\boxtimes n}$ of size $\vartheta_7^n e^{-\epsilon_n n}$ ($\epsilon_n \to 0$) whose weighted neighborhood load $L_C(y) = \sum_{x \in C} a_*^{h(x,y)} \mathbf{1}\{\|x-y\|_\infty \le 1\}$ never exceeds $1$ at any point $y \in \mathbb{Z}_7^n$ ($a_* = \frac{1}{2\cos(\pi/7)} \approx 0.554958$).

In Stage 27, we reduced attacking $\Theta(C_7) < \vartheta(C_7)$ via this quiet normal form to two sharp open questions:
1. **`L1.1'(a)` (Active-Cone Suppression):** When we inspect the exact $\{0, 1\}$-valued $2^n$-gauge covering field $F(y, z) \in \{0, 1\}$ (telling us whether a $2^n$-clique box anchored at $y$ in corner direction $z \in \{\pm 1\}^n$ contains a codeword), its 3-wave Fourier bispectrum obeys the exact sum rule $\mathrm{pure\_Z3}(1) + \mathrm{mixed\_A}(1) = +\rho_S(1 - O(0.9479^n))$, where $\rho_S = \frac{2^n |C|}{7^n} \approx 0.9479^n$. Does being near $\vartheta_7^n$ force the mixed active-frequency part `mixed_A(1)` to vanish relative to $\rho_S$?
2. **`L1.1'(b)` & `R2-A` (3-Wave Chiral Lock & Sparse Half-Slices):** Once the bispectrum is confined to stop-band frequencies $\mathcal{Z}_n$ (modes containing at least one $\pm 3$ coordinate), does the combination of `pure_Z3(1) = +\rho_S`, the 6-permutation symmetrized 7-Cycle Chiral Triangle $\mathcal{T}_3^{\Delta,\mathrm{sym}} \ge 0$, the frozen pair distances $(36.30\%, 49.86\%, 13.84\%)$, the `+0.167519` 2-step $\pm 3$ wrap-around bridge, zero clique-suffix headroom, and sparse $\le 0.6461^{n/2}$ Lovász half-slices force a contradiction?

**In Stage 28 Cycle 1, we went directly at the throat of `L1.1'(a)`, `L1.1'(b)`, and `R2-A` and discovered BOTH five brand-new, zero-computer all-$n$ theorems AND three crucial anti-mirage refutations that completely sharpen the battlefield:**

### Five Brand-New Proved All-$n$ Theorems (Zero Computer, Valid for Every $n \ge 1$)
1. **Theorem A2-1 (Exact Boolean Cross-Term Elimination):** For **every** independent set $C \subseteq C_7^{\boxtimes n}$ (zero quietness needed!), all cross-terms mixing active frequencies $\mathcal{A}_n$ with the stop-band bulk $\mathcal{Z}_n$ cancel algebraically out of `mixed_A(1)`:
   $$\mathrm{mixed\_A}(1) \;=\; 3\,\mathbb{E}_{y,z}\bigl[(1 - \rho_S - F)\, F_{\mathcal{A}}^2\bigr] \;+\; \mathbb{E}_{y,z}\bigl[F_{\mathcal{A}}^3\bigr].$$
   The first term is trapped tightly in $[-3\rho_S \|F_{\mathcal{A}}\|_{L^2}^2,\; +3(1-\rho_S)\|F_{\mathcal{A}}\|_{L^2}^2]$, and the second term $\mathbb{E}[F_{\mathcal{A}}^3]$ involves **zero** stop-band modes and **zero** mod-7 wrap-arounds!
2. **Theorem A2-2 (Exact Lovász-vs-$S$ Spectral Identity & Universal Inner-Active Annihilation):** Writing the unit-norm $S$-spectrum $|\psi(\xi)|^2 := \frac{b_n(\xi)|\widehat{\sigma}(\xi)|^2}{7^n |C|}$ ($\sum_\xi |\psi(\xi)|^2 = 1$, $\|F_{\mathcal{A}}\|_{L^2}^2 = \rho_S \sum_{\mathcal{A}_n} |\psi|^2$), **every** independent set $C \subseteq C_7^{\boxtimes n}$ of **any** size obeys:
   $$\sum_{\xi \in \mathcal{A}_n} \Bigl(\prod_{j=1}^n \frac{\lambda_1(\xi_j)}{b_1(\xi_j)}\Bigr)\, |\psi(\xi)|^2 \;=\; 1 - \frac{|C|}{\vartheta_7^n} \;\le\; 1, \qquad \frac{\lambda_1}{b_1} = (1.054958,\; 1.042213,\; \mathbf{0.968541},\; 0).$$
   Unconditionally (zero quietness needed!), **100% of the Inner Active Core $\mathcal{A}_n^{(1)} = \{0, \pm 1\}^n \setminus \{0\}$** is exponentially crushed ($\le 0.959497^n$), and **every active frequency with $n_2(\xi) \le (0.5640 - \delta)n$** is exponentially dead ($\le e^{-c(\delta)n}$)! This also reveals in one line why $C_5$ is fundamentally easier than $C_7$: on $C_5$, $\min_{k \in \{0,1\}} \lambda_1(k)/b_1(k) = 1.055728 > 1$ crushes **all** of $\mathcal{A}_n \cup \{0\}$ to $\le 0.947214^n$ in one line, whereas on $C_7$ the $k = \pm 2$ shell dips `3.15%` below $1$, carving out the narrow **High-$\pm 2$ Active Cap $\mathcal{A}_n^{\mathrm{cap}}$** ($n_2(\xi) \ge 0.5640\,n$).
3. **Theorem A2-3 (Universal Observer-Load Flattening & High-Weight Active Push):** For **every** independent set $C \subseteq C_7^{\boxtimes n}$ of size $|C| = \vartheta_7^n e^{-\epsilon_n n}$ with $\epsilon_n n \to \infty$ (zero quietness needed!), the observer-weighted average load MUST collapse to zero:
   $$\mathbb{E}_{P_Y}\bigl[L_C^{(a_*)}(Y)\bigr] \;=\; \frac{\vartheta_7^n}{|C|}\,\mathbb{E}_y\bigl[L_C^{(a_*)}(y)^2\bigr] \;\le\; \exp\Bigl(-c\,\frac{\epsilon_n n}{\ln(1/\epsilon_n)}\Bigr) \;\longrightarrow\; 0.$$
   In plain English: no high-rate code can pack $L_C(y) \approx 1$ onto an $e^{-\epsilon_n n}$-fraction "island" of $\mathbb{Z}_7^n$ and $0$ elsewhere; $L_C(y)$ must flatten out strictly below $1$ across $\mathbb{Z}_7^n$, pushing 100% of the Lovász active defect to growing Hamming weight $\mathrm{wt}(\xi) = \Omega(\epsilon_n n / \ln(1/\epsilon_n)) \to \infty$.
4. **Theorem A2-4 (Exact Universal $(\alpha_0, \alpha_1)$ Contact-Fraction Bounds & Single-Stop-Band $n_3 = 1$ Annihilation — Biggest Structural Discovery of Cycle 1!):** For **every** independent set $C \subseteq C_7^{\boxtimes n}$ (zero quietness needed!), the $Z$-weighted pair contact fractions obey exact term-by-term positive Fourier identities:
   $$\alpha_0^{(Z)}(C) \;\ge\; (1-p_*)^2 + \frac{p_*^2}{2} = 0.362994, \qquad \alpha_1^{(Z)}(C) \;\le\; 2p_*(1-p_*) = 0.498643,$$
   with exact slack:
   $$0.498643 - \alpha_1^{(Z)}(C) \;=\; \frac{1}{\mathbb{E}_{P_Y}[L_C(Y)]}\left[\sum_{\xi \in \mathcal{A}_n} \Bigl(\frac{0.015208\,n_1(\xi) + \mathbf{1.369762}\,n_2(\xi)}{n}\Bigr) w_q(\xi)|\psi(\xi)|^2 \;+\; \frac{2}{n}\sum_{\substack{\xi \in \mathcal{Z}_n \\ \mathbf{n_3(\xi) = 1}}} \frac{\lambda_{n-1}(\xi_{-j})^2}{v_*^n\, b_n(\xi)}|\psi(\xi)|^2\right] \ge 0.$$
   **Massive Payoff:** On our real 5D record crystal power `(C_7^5 (367))^m` (rate `3.257866`), $\alpha_1^{(Z)} = 0.306760$ permanently misses `0.498643` by **`0.191883`**, and **`98.34%` of that gap comes from its single-stop-band ($n_3 = 1$) shell** (which carries `> 85%` of `367`'s stop-band energy)! Conversely, on any extremal quiet code $C_n^{\mathrm{ext}}$ (`Thm V1` forces $\alpha_1^{(Z)} \to 0.498643$), **BOTH the $L_C$-weighted Active Cap AND the entire $n_3 = 1$ single-stop-band shell MUST vanish**, forcing stop-band correlations to entangle **multiple coordinates simultaneously ($n_3(\xi) \ge 2$)**!
5. **Theorem A2-5 (Exact Quiet Operator Contraction & Active-Frequency Toeplitz Bound):** Every $a_*$-quiet code $C \subseteq C_7^{\boxtimes n}$ obeys $0 \preceq A_C = \frac{1}{v_*^n} K_C^\top K_C \preceq \mathcal{M}_C \preceq I_{|C|}$ and equivalently $0 \preceq \frac{1}{v_*^n} K_{a_*} D_\sigma K_{a_*} \preceq I_{7^n}$ — yielding in Fourier space the exact PSD matrix inequality $\frac{1}{\vartheta_7^n}[\widehat{\sigma}(\xi - \eta)]_{\xi,\eta \in \mathcal{A}_n \cup \{0\}} \preceq \mathrm{diag}(\Phi_n(\xi)^{-2})$, which directly couples active frequencies to stop-band differences $\xi - \eta \in \mathcal{Z}_n$ and provides a ready-made PSD covariance kernel for Attack 3's rigorous interpolation!

### Three Crucial Anti-Mirage Refutations (Saving Months of Wasted Proofs!)
1. **Catch #1 (`L1.1'(a)` Cannot Follow From 2-Point Delsarte Alone When $\epsilon_n n \to \infty$):** Because every thinned quiet sequence $C_n^{\mathrm{ext}}$ has $\epsilon_n n \to \infty$, we have $1 - |C_n^{\mathrm{ext}}|/\vartheta_7^n \to 1$ (not $0$!). Exact $B_n$ Delsarte LPs up to $n = 10$ prove that without `Thm V1`'s contact pin $\alpha_1 \to 0.498643$, valid 2-point distributions at $|C| = 0.5\,\vartheta_7^n$ can keep $\sum_{\mathcal{A}_n} |\psi|^2 \approx 0.511$ inside the Active Cap $\mathcal{A}_n^{\mathrm{cap}}$ ($n_2 \ge 0.564\,n$) by balancing the Face-Contact Law ($\mathbb{E}[\sin^2] \le 0.25$, violated everywhere on $\mathcal{A}_n^{\mathrm{cap}}$ where $\sin^2 \ge 0.382644$!) against low-weight $n_3 = 1$ modes. Adding `Thm V1`'s $\alpha_1$ pin immediately forces $\sum_{\mathcal{A}_n} |\psi|^2$ downward monotonically (`0.475 -> 0.409` across $n = 2..8$) precisely because **Theorem A2-4** annihilates those $n_3 = 1$ balancing modes!
2. **Catch #2 (The `(367)^m` Litmus Test Kills Qualitative-Only `L1.1'(b)` Attempts!):** We proved **analytically and exactly** that the known constructive block power **`(C_7^5 (367))^m`** (rate `3.257866`) ALREADY obeys $\|F_{\mathcal{A}}\|_{L^2}^2/\rho_S = 0.9519^n \to 0$, **`pure_Z3(1) = +\rho_S(1 - O(0.9519^n))`** (`+0.9786\,\rho_S` by $D = 100$!), AND **`T_3^{\Delta,\mathrm{sym}}(S; 1) \ge 0`** (`0.8148^n > \rho_S^3 = 0.8065^n`!). **Therefore, NO qualitative contradiction between `pure_Z3(1) = +\rho_S` and `T_3^{\Delta,\mathrm{sym}} \ge 0` can ever succeed unless it explicitly uses what `(367)^m` FAILS** — namely: (i) **`Thm A2-4`'s $n_3 = 1$ annihilation** (forcing `pure_Z3 = +\rho_S` using strictly entangled $n_3 \ge 2$ modes!), (ii) **exact $a_*$-quietness $L_C^{(a_*)} \le 1$** (`(367)^m` blows up as $\max L = 1.2658^m \to \infty$!), (iii) **zero clique-suffix headroom & exact $4.5226^{n/2}$ sparse Lovász-face half-slices**, and (iv) **the `Thm V1` 3-word chiral wrap-around shell (`+0.167519` bridge)**.
3. **Catch #3 (KL vs. $L^2$ Sign-Thermalization Threshold Split):** Even though `POSTERIOR.md` proves KL sign thermalization $I(Y; Z_{\delta_*}) = o(n)$ at $\delta_* = 0.021622$ ($\rho_* = 0.956757$), we proved that the exact $L^2$ norm of $P_{Y, Z_{\delta_*}}/U$ still blows up exponentially as `1.033119^n` from the rare high-Hamming-weight tail (the $L^2$ threshold sits at $\delta_{L^2} = 0.052256$, $\rho_{L^2} = 0.895488$). Never substitute $L^2$ thermalization for KL thermalization at $\delta_*$!

---

## §1. Exact Mathematical Setup & Notation (Natively at All $n \to \infty$)

Let $a_* := \frac{1}{2\cos(\pi/7)} = 0.5549581321$, $v_* := 1 + 2a_* = 2.1099162642$, $\vartheta_7 := \frac{7}{v_*} = 3.3176672074$, and $p_* := \frac{2a_*}{v_*} = 0.5260475418$. For any independent set $C \subseteq C_7^{\boxtimes n}$ with indicator $\sigma := \mathbf{1}_C \in \{0, 1\}^{\mathbb{Z}_7^n}$:

1. **Box Covering Gauge Field & Unit-Norm $S$-Spectrum:**
   For $y \in \mathbb{Z}_7^n$ and $z \in \{-1, +1\}^n$, $F(y, z) := (B_n^{(z)} * \sigma)(y) = \sum_{x \in C} \prod_{j=1}^n \mathbf{1}\{y_j - x_j \in \{0, -z_j\}\} \in \{0, 1\}$, with box density $\rho_S := \mathbb{E}_{y,z}[F(y,z)] = \frac{2^n |C|}{7^n}$ (`0.94790492^n` at $|C| = \vartheta_7^n$). In 1D Fourier space (symmetric residues $k \in \{-3, -2, -1, 0, +1, +2, +3\}$):
   - $c_1(k) := 2\cos(\frac{\pi k}{7}) = (2.000000,\; 1.801938,\; 1.246980,\; 0.445042)$,
   - $b_1(k) := \frac{c_1(k)^2}{2} = 2\cos^2(\frac{\pi k}{7}) = 1 + \cos(\frac{2\pi k}{7}) = (2.000000,\; 1.623490,\; 0.777479,\; 0.099031)$,
   - $\lambda_1(k) := 1 + 2a_*\cos(\frac{2\pi k}{7}) = v_* \Phi_1(k) = (2.109916,\; 1.692021,\; 0.753020,\; 0.000000)$.

   Define the **unit-norm normalized $S$-amplitude** $\psi(\xi) := \frac{\sqrt{b_n(\xi)}\,\widehat{\sigma}(\xi)}{\sqrt{7^n |C|}}$ (where $b_n(\xi) = \prod_{j=1}^n b_1(\xi_j)$). By `S`-Parseval (`Thm H1.1`), $\sum_{\xi \in \mathbb{Z}_7^n} |\psi(\xi)|^2 = 1$ and $|\psi(0)|^2 = \rho_S$.
2. **Frequency Partition:** $\mathbb{Z}_7^n = \{0\} \sqcup \mathcal{A}_n \sqcup \mathcal{Z}_n$, where $\mathcal{Z}_n := \{\xi : n_3(\xi) \ge 1\}$ is the Lovász stop-band ($\lambda_n(\xi) = 0$) and $\mathcal{A}_n := \{0, \pm 1, \pm 2\}^n \setminus \{0\}$ is the active cone ($\lambda_n(\xi) > 0$), which further splits into:
   - the **Inner Active Core** $\mathcal{A}_n^{(1)} := \{0, \pm 1\}^n \setminus \{0\}$,
   - the **Dead Outer Shell** $\mathcal{A}_n^{\mathrm{dead}} := \{\xi \in \mathcal{A}_n : \lambda_n(\xi) > b_n(\xi)\}$ (which includes all of $\mathcal{A}_n^{(1)}$ and every active mode with $n_2(\xi) < 0.5640\,n$), and
   - the **High-$\pm 2$ Active Cap** $\mathcal{A}_n^{\mathrm{cap}} := \{\xi \in \mathcal{A}_n : \lambda_n(\xi) \le b_n(\xi)\}$ ($0.053501 n_0 + 0.041346 n_1 \le 0.031965 n_2$).
3. **Orthogonal Physical-Space Decomposition:** Write $F(y, z) = \rho_S + F_{\mathcal{A}}(y, z) + F_{\mathcal{Z}}(y, z)$, where $F_{\mathcal{A}}, F_{\mathcal{Z}}$ are the Fourier projections of $F$ onto $\mathcal{A}_n$ and $\mathcal{Z}_n$. Then $\|F_{\mathcal{A}}\|_{L^2}^2 = \rho_S \sum_{\xi \in \mathcal{A}_n} |\psi(\xi)|^2$ and $\|F_{\mathcal{Z}}\|_{L^2}^2 = \rho_S \sum_{\xi \in \mathcal{Z}_n} |\psi(\xi)|^2$.
4. **Observer Load & 1-Step Pair Kernel:** $L_C^{(a_*)}(y) := \sum_{x \in C} K_{a_*}(y, x)$ with $K_{a_*}(y, x) := a_*^{h(x,y)}\mathbf{1}\{\|x-y\|_\infty \le 1\}$, and $Z_n(d) := (K_{a_*} * K_{a_*})(d) = \prod_{j=1}^n Z_1(d_j)$ where $Z_1(0) = 1 + 2a_*^2 = 1.615957$, $Z_1(\pm 1) = 2a_* = 1.109916$, $Z_1(\pm 2) = a_*^2 = 0.307979$, $Z_1(\pm 3) = 0$. Define the $Z$-weighted pair distribution $q_Z(d) := \frac{Z_n(d)\, p_C(d)}{\sum_{d'} Z_n(d')\, p_C(d')}$ (where $p_C(d) := \frac{1}{|C|}|\{x \in C : x + d \in C\}|$), with mean distance fractions $\alpha_r^{(Z)}(C) := \mathbb{E}_{d \sim q_Z}[\frac{n_r(d)}{n}]$ ($r \in \{0, 1, 2\}$). On any extremal quiet code $C_n^{\mathrm{ext}}$ (`Thm V1`), $q_Z$ matches the posterior transition law $q(d)$ up to $e^{o(n)}$ and satisfies $(\alpha_0^{(Z)}, \alpha_1^{(Z)}, \alpha_2^{(Z)}) \to (0.362994,\; 0.498643,\; 0.138363)$.

---

## §2. Attack on `L1.1'(a)`: Five Proved All-$n$ Theorems & Exact Pinning of the High-$\pm 2$ Active Cap

### 2.1 Theorem A2-1 (`[PROVED — ZERO-COMPUTER, ALL-n]`): Exact Boolean Cross-Term Elimination in `mixed_A(1)`

> **Theorem A2-1 (Exact Physical-Space Identity for `mixed_A(1)`).**  
> For **every** $n \ge 1$ and **every** independent set $C \subseteq C_7^{\boxtimes n}$ (zero quietness required!), let $G := F - \rho_S = F_{\mathcal{A}} + F_{\mathcal{Z}}$. Then:
> $$\mathrm{mixed\_A}(1) \;:=\; \mathbb{E}_{y,z}\bigl[G^3 - F_{\mathcal{Z}}^3\bigr] \;=\; 3\,\mathbb{E}_{y,z}\bigl[(1 - \rho_S - F)\, F_{\mathcal{A}}^2\bigr] \;+\; \mathbb{E}_{y,z}\bigl[F_{\mathcal{A}}^3\bigr].$$
> In particular:
> 1. **Total Elimination of $(\mathcal{A}, \mathcal{Z}, \mathcal{Z})$ & $(\mathcal{A}, \mathcal{A}, \mathcal{Z})$ Cross-Terms:** Because $F(y, z) \in \{0, 1\}$ pointwise, $-\rho_S \le 1 - \rho_S - F \le 1 - \rho_S$, so the first term is strictly trapped in
>    $$-3\rho_S\,\|F_{\mathcal{A}}\|_{L^2}^2 \;\le\; 3\,\mathbb{E}_{y,z}\bigl[(1 - \rho_S - F)\, F_{\mathcal{A}}^2\bigr] \;\le\; 3(1 - \rho_S)\,\|F_{\mathcal{A}}\|_{L^2}^2.$$
> 2. **Wrap-Free Pure Active Cube:** In Fourier space, the remaining term $\mathrm{pure\_A3}(1) := \mathbb{E}_{y,z}[F_{\mathcal{A}}^3]$ equals
>    $$\mathbb{E}_{y,z}\bigl[F_{\mathcal{A}}^3\bigr] \;=\; \rho_S^{3/2} \sum_{\substack{\xi,\eta,\zeta \in \mathcal{A}_n \\ \xi+\eta+\zeta \equiv 0 \pmod 7}} \psi(\xi)\,\psi(\eta)\,\psi(\zeta),$$
>    with **identically zero** odd-wrap signs $(-1)^w = +1$ (since $\{0, \pm 1, \pm 2\}^3$ never sums to $\pm 7$!).
> 3. **Exact Normalized 3-Wave Sum Rule:** Dividing $\mathrm{pure\_Z3}(1) + \mathrm{mixed\_A}(1) = \rho_S(1-\rho_S)(1-2\rho_S)$ by $\rho_S^{3/2}$ yields
>    $$\sum_{\substack{\xi,\eta,\zeta \neq 0 \\ \xi+\eta+\zeta \equiv 0 \pmod 7}} (-1)^{w(\xi,\eta,\zeta)}\,\psi(\xi)\,\psi(\eta)\,\psi(\zeta) \;=\; \frac{(1 - \rho_S)(1 - 2\rho_S)}{\sqrt{\rho_S}} \;=\; \Bigl(\frac{7}{2|C|^{1/n}}\Bigr)^{n/2}\bigl(1 - O(\rho_S)\bigr),$$
>    where $w(\xi, \eta, \zeta) := \sum_{j=1}^n \mathbf{1}\{\xi_j + \eta_j + \zeta_j = \pm 7\}$ counts odd-wrap coordinates (`1.027115^n` at $|C| = \vartheta_7^n$).

**Proof (4 lines, exact):** Since $F \in \{0, 1\}$, $F^2 = F$, hence $G^2 = (F - \rho_S)^2 = (1 - 2\rho_S) G + \rho_S(1 - \rho_S)$. Substituting $F_{\mathcal{Z}} = G - F_{\mathcal{A}}$ gives $G^3 - F_{\mathcal{Z}}^3 = 3G^2 F_{\mathcal{A}} - 3 G F_{\mathcal{A}}^2 + F_{\mathcal{A}}^3 = 3(1-2\rho_S) G F_{\mathcal{A}} + 3\rho_S(1-\rho_S) F_{\mathcal{A}} - 3 G F_{\mathcal{A}}^2 + F_{\mathcal{A}}^3$. Taking $\mathbb{E}_{y,z}[\,\cdot\,]$ and using Fourier orthogonality $\mathbb{E}[F_{\mathcal{A}}] = 0$ and $\mathbb{E}[G F_{\mathcal{A}}] = \mathbb{E}[F_{\mathcal{A}}^2]$ gives $3(1 - 2\rho_S)\mathbb{E}[F_{\mathcal{A}}^2] - 3\mathbb{E}[(F - \rho_S)F_{\mathcal{A}}^2] + \mathbb{E}[F_{\mathcal{A}}^3] = 3\mathbb{E}[(1 - \rho_S - F)F_{\mathcal{A}}^2] + \mathbb{E}[F_{\mathcal{A}}^3]$. Verified to `< 5.6e-17` on $C_7^2(10), C_7^3(32), C_7^4(108), C_7^5(367)$. $\square$

---

### 2.2 Theorem A2-2 (`[PROVED — ZERO-COMPUTER, ALL-n]`): Exact Lovász-vs-$S$ Identity & Universal Inner-Active Kill

> **Theorem A2-2 (Exact Lovász-vs-$S$ Spectral Identity — Universal Across All Independent Sets).**  
> For **every** $n \ge 1$ and **every** independent set $C \subseteq C_7^{\boxtimes n}$ of **any** size $|C| \ge 1$:
> $$\sum_{\xi \in \mathcal{A}_n} \Bigl(\prod_{j=1}^n \frac{\lambda_1(\xi_j)}{b_1(\xi_j)}\Bigr)\, |\psi(\xi)|^2 \;=\; 1 - \frac{|C|}{\vartheta_7^n} \;\le\; 1,$$
> where $\frac{\lambda_1(0)}{b_1(0)} = 1.05495813$, $\frac{\lambda_1(\pm 1)}{b_1(\pm 1)} = 1.04221257$, $\frac{\lambda_1(\pm 2)}{b_1(\pm 2)} = \mathbf{0.96854106} < 1$, and $\frac{\lambda_1(\pm 3)}{b_1(\pm 3)} = 0$. Consequently:
> 1. **Unconditional Inner-Active-Core Annihilation:** On $\mathcal{A}_n^{(1)} = \{0, \pm 1\}^n \setminus \{0\}$, $\frac{\lambda_n(\xi)}{b_n(\xi)} \ge 1.04221257^n$, so
>    $$\sum_{\xi \in \mathcal{A}_n^{(1)}} |\psi(\xi)|^2 \;\le\; \Bigl(1 - \frac{|C|}{\vartheta_7^n}\Bigr)\,(0.959497)^n.$$
> 2. **Unconditional Dead-Shell Annihilation:** For every $\delta > 0$, every active frequency $\xi \in \mathcal{A}_n$ satisfying $0.053501\,n_0(\xi) + 0.041346\,n_1(\xi) - 0.031965\,n_2(\xi) \ge \delta n$ (in particular, **every active frequency with $n_2(\xi) \le (0.56400 - \delta')n$**!) obeys
>    $$\sum_{\xi \in \mathcal{A}_n^{\mathrm{dead}}(\delta)} |\psi(\xi)|^2 \;\le\; \Bigl(1 - \frac{|C|}{\vartheta_7^n}\Bigr)\, e^{-\delta n} \;\le\; e^{-\delta n}.$$
> 3. **Exact Quiet-Variance Domination:** The quiet-variance weight $w_q(\xi) := \prod_{j=1}^n \frac{v_* \Phi_1(\xi_j)^2}{b_1(\xi_j)} = \Phi_n(\xi)\,\frac{\lambda_n(\xi)}{b_n(\xi)}$ is strictly dominated coordinate-by-coordinate by $\frac{\lambda_n(\xi)}{b_n(\xi)}$ (since $\Phi_1(k) \le 1$), and on the entire surviving High-$\pm 2$ Active Cap $\mathcal{A}_n^{\mathrm{cap}}$, $\max_{\xi \in \mathcal{A}_n^{\mathrm{cap}}} w_q(\xi) = (1.054958)^{0.3740n}(0.345668)^{0.6260n} = \mathbf{0.524835^n}$.
> 4. **Sharp 3-Cycle Structural Contrast ($C_5$ vs. $C_6$ vs. $C_7$):**
>    - On **$C_5^{\boxtimes n}$**: $\frac{\lambda_1^{(5)}}{b_1^{(5)}} = (1.118034,\; \mathbf{1.055728},\; 0)$, so $\sum_{\mathcal{A}_n \cup \{0\}} |\psi|^2 \le \mathbf{0.947214^n \to 0}$ unconditionally in one line!
>    - On **$C_6^{\boxtimes n}$**: $\frac{\lambda_1^{(6)}}{b_1^{(6)}} = (1,\; 1,\; 1,\; 0/0)$ with $b_1(3) = 0$, so $100\%$ of $|\psi|^2$ lives in $\mathcal{A}_n \cup \{0\}$!
>    - On **$C_7^{\boxtimes n}$**: **only** the outer active shell $k = \pm 2$ dips `3.15%` below $1$, isolating $\mathcal{A}_n^{\mathrm{cap}}$ ($n_2(\xi) \ge 0.5640\,n$) as the **sole** active frequency window not unconditionally killed by Lovász's 2-point SDP!

**Proof (3 lines, exact):** Because $M_n(d) = \prod_{j=1}^n (\mathbf{1}_{d_j=0} + a_*\mathbf{1}_{|d_j|=1})$ is supported exclusively on edges $\cup \{0\}$ where $p_C(0) = 1$ and $p_C(E) = 0$, Parseval gives $1 = \frac{1}{7^n}\sum_\xi \lambda_n(\xi)\widehat{p_C}(\xi) = \frac{v_*^n |C|}{7^n} + \sum_{\xi \in \mathcal{A}_n} \frac{\lambda_n(\xi)}{b_n(\xi)} \frac{b_n(\xi)\widehat{p_C}(\xi)}{7^n} = \frac{|C|}{\vartheta_7^n} + \sum_{\xi \in \mathcal{A}_n} \frac{\lambda_n(\xi)}{b_n(\xi)} |\psi(\xi)|^2$. Verified to `< 1e-15` on $C_7^2, C_7^3, C_7^4, C_7^5$. $\square$

---

### 2.3 Theorem A2-3 (`[PROVED — ZERO-COMPUTER, ALL-n]`): Universal Observer-Load Flattening & High-Weight Active Push

> **Theorem A2-3 (Load-Flattening Theorem for Every High-Rate Independent Set on $C_7^{\boxtimes n}$).**  
> Let $C \subseteq C_7^{\boxtimes n}$ be **any** independent set (zero quietness needed!) of size $|C| = \vartheta_7^n e^{-\epsilon n}$ ($\epsilon > 0$). Then for every integer cutoff $1 \le k_0 \le n$:
> $$\mathbb{E}_{P_Y}\bigl[L_C^{(a_*)}(Y)\bigr] \;=\; \frac{\vartheta_7^n}{|C|}\,\mathbb{E}_y\bigl[L_C^{(a_*)}(y)^2\bigr] \;\le\; e^{-\epsilon n}\sum_{k=0}^{k_0 - 1} \binom{n}{k}\bigl(2\Phi_1(1)^2 + 2\Phi_1(2)^2\bigr)^k \;+\; \Bigl(1 - e^{-\epsilon n}\Bigr)\,\Phi_1(1)^{k_0},$$
> where $2\Phi_1(1)^2 + 2\Phi_1(2)^2 = 1.540958$ and $\Phi_1(1) = 0.801938$. In particular:
> 1. **Asymptotic Collapse Whenever $\epsilon_n n \to \infty$:** Choosing $k_0 = \lfloor \frac{\epsilon_n n}{2\ln(n/(\epsilon_n n)) + 10}\rfloor$ yields
>    $$\mathbb{E}_{P_Y}\bigl[L_C^{(a_*)}(Y)\bigr] \;\le\; \exp\Bigl(-c\,\frac{\epsilon_n n}{\ln(1/\epsilon_n)}\Bigr) \;\longrightarrow\; 0$$
>    (for fixed $\epsilon = 0.01819$ on `367^m`: $\le 0.999479^n$; actual `367^m` is $0.98430^n$; on a single vertex $C=\{0\}$ the formula reproduces the exact $(1+2a_*^2)^n/v_*^n = 0.765887^n$!).
> 2. **High-Weight Active Push:** Applying the identical cutoff at $\Phi_n^0$ ($\sum_{\xi \in \mathcal{A}_n \cup \{0\}} \Phi_n(\xi) = \vartheta_7^n$) proves that whenever $\epsilon_n n \to \infty$, **100% of the Lovász active defect** $\sum_{\xi \in \mathcal{A}_n} \frac{\lambda_n(\xi)}{b_n(\xi)}|\psi(\xi)|^2 = 1 - e^{-\epsilon_n n}$ must live at growing Hamming weight $\mathrm{wt}(\xi) = \Omega\bigl(\frac{\epsilon_n n}{\ln(1/\epsilon_n)}\bigr) \to \infty$!

**Proof (4 lines, exact):** By Parseval, $\mathbb{E}_{P_Y}[L_C(Y)] = \frac{|C|}{\vartheta_7^n} + \sum_{\xi \in \mathcal{A}_n} \Phi_n(\xi)\,\frac{\lambda_n(\xi)}{b_n(\xi)}|\psi(\xi)|^2$. For $\mathrm{wt}(\xi) < k_0$, the exact real-code cap $|\widehat{\sigma}(\xi)| \le |C|$ implies $\Phi_n(\xi)\frac{\lambda_n(\xi)}{b_n(\xi)}|\psi(\xi)|^2 = \frac{v_*^n \Phi_n(\xi)^2}{7^n |C|}|\widehat{\sigma}(\xi)|^2 \le \frac{|C|}{\vartheta_7^n}\Phi_n(\xi)^2$, whose sum over weight-$k$ active modes is $e^{-\epsilon n}\binom{n}{k}(2\Phi_1(1)^2 + 2\Phi_1(2)^2)^k$. For $\mathrm{wt}(\xi) \ge k_0$, $\Phi_n(\xi) \le \Phi_1(1)^{k_0}$ (since $\Phi_1(2) = 0.3569 < \Phi_1(1) = 0.8019$), and Theorem A2-2 caps the remaining sum by $(1 - e^{-\epsilon n})\Phi_1(1)^{k_0}$. $\square$

---

### 2.4 Theorem A2-4 (`[PROVED — ZERO-COMPUTER, ALL-n]`): Exact Universal $(\alpha_0, \alpha_1)$ Fourier Defect Identities & Single-Stop-Band ($n_3 = 1$) Annihilation

> **Theorem A2-4 (Exact Pair-Contact Fourier Defect Identities on $C_7^{\boxtimes n}$ — Verified to `1.67e-16`).**  
> For **every** $n \ge 1$, **every** $a \in (0, 0.633223]$ with $\lambda_1^{(a)}(k) \ge 0$ (in particular $a = a_* = 0.554958$!), and **every** independent set $C \subseteq C_7^{\boxtimes n}$ (zero quietness needed!):
> 1. **Exact Universal $\alpha_0$ Floor & $\alpha_1$ Ceiling:**
>    $$\alpha_0^{(Z)}(C) \;\ge\; (1-p_*)^2 + \frac{p_*^2}{2} \;=\; 0.362994, \qquad \alpha_1^{(Z)}(C) \;\le\; 2p_*(1-p_*) \;=\; 0.498643.$$
> 2. **Exact Term-by-Term Nonnegative $\alpha_1$-Defect Identity (Zero Approximation):**
>    $$2p_*(1-p_*) - \alpha_1^{(Z)}(C) \;=\; \frac{1}{\mathbb{E}_{P_Y}[L_C(Y)]}\left[\sum_{\xi \in \mathcal{A}_n} \Bigl(\frac{0.015208\,n_1(\xi) + \mathbf{1.369762}\,n_2(\xi)}{n}\Bigr) w_q(\xi)|\psi(\xi)|^2 \;+\; \frac{2}{n}\sum_{\substack{\xi \in \mathcal{Z}_n \\ \mathbf{n_3(\xi) = 1}}} \frac{\lambda_{n-1}(\xi_{-j})^2}{v_*^n\, b_n(\xi)}|\psi(\xi)|^2\right].$$
>    *(Every single mode with $n_3(\xi) \ge 2$ contributes identically $0$!)*
> 3. **Exact Single-Stop-Band ($n_3 = 1$) Annihilation on Extremal Quiet Codes:** On any extremal quiet sequence $C_n^{\mathrm{ext}}$ at $a_*$, `Thm V1` forces $\alpha_1^{(Z)}(C_n^{\mathrm{ext}}) \to 2p_*(1-p_*)$ (and $\alpha_0^{(Z)} \to 0.362994$), which **simultaneously drives BOTH sums on the right-hand side to $0$**:
>    - All $L_C$-weighted active energy (penalized `90x` more strongly on $k = \pm 2$ [`1.3698`] than $k = \pm 1$ [`0.0152`]!) must vanish; AND
>    - The **entire single-stop-band ($n_3 = 1$) shell** (weighted by $\frac{2}{n}\frac{\lambda_{n-1}(\xi_{-j})^2}{v_*^n b_n(\xi)}$) must vanish relative to $\mathbb{E}_{P_Y}[L_C(Y)]$!

**Proof (5 lines, exact):** Decompose the 1D pair kernel $Z_1(d) = (1+2a_*^2)\mathbf{1}_{d=0} + 2a_*\mathbf{1}_{|d|=1} + a_*^2\mathbf{1}_{|d|=2}$, whose Fourier transforms are $f_0(k) = 1+2a_*^2$, $f_1(k) = 4a_*\cos(\frac{2\pi k}{7})$, $f_2(k) = 2a_*^2\cos(\frac{4\pi k}{7})$ summing to $\lambda_1(k)^2 = (1 + t)^2$ ($t := 2a_*\cos\frac{2\pi k}{7}$). By Parseval, $\sum_d p_C(d) Z_n(d) = \frac{v_*^n}{7^n}\sum_\xi \Phi_n(\xi)^2 \widehat{p_C}(\xi) = v_*^n \mathbb{E}_{P_Y}[L_C(Y)]$, while $\sum_d p_C(d) Z_n(d)\frac{n_1(d)}{n} = \frac{1}{7^n}\sum_\xi \bigl(\frac{1}{n}\sum_{j=1}^n f_1(\xi_j)\prod_{i \neq j}\lambda_1(\xi_i)^2\bigr)\widehat{p_C}(\xi)$.
- On $\mathcal{A}_n \cup \{0\}$ ($n_3 = 0$), $\frac{f_1(k)}{\lambda_1(k)^2} - \frac{4a_*}{(1+2a_*)^2} = \frac{2(t - 2a_*)(1 - 2a_* t)}{(1+t)^2(1+2a_*)^2} \le 0$ for all $k \in \{0, \pm 1, \pm 2\}$ (since $4a_*^2\cos(2\pi/7) = 0.768086 < 1$!), giving exact negative weights $(0,\; -0.015208,\; -1.369762)$.
- On $n_3(\xi) = 1$ (unique coordinate $j$ with $\xi_j = \pm 3$), $\lambda_1(\pm 3) = 0$ kills every term $i \neq j$ and leaves **only** $\frac{1}{n} f_1(\pm 3)\prod_{i \neq j}\lambda_1(\xi_i)^2 = \frac{-2}{n}\lambda_{n-1}(\xi_{-j})^2$ (since $4a_*\cos(6\pi/7) = -4a_*\cos(\pi/7) = -2$ identically!).
- On $n_3(\xi) \ge 2$, at least one factor $\lambda_1(\xi_i)^2 = 0$ survives in every term $j$, so the contribution is identically $0$.
Similarly, $f_0(k) = 1 + 2a_*^2 > 0$ gives $\frac{f_0(k)}{\lambda_1(k)^2} - \alpha_0 \ge 0$ everywhere (`0, +0.201446, +2.486819` on $\mathcal{A}_n$ and `+1.615957` on $n_3 = 1$). Verified to **`1.67e-16`** on `C_7^5 (367)` and `I_5^m`! $\square$

---

### 2.5 Theorem A2-5 (`[PROVED — ZERO-COMPUTER, ALL-n]`): Exact Quiet Operator Contraction & Active-Toeplitz Inequality

> **Theorem A2-5 (Exact Operator Sandwich for Every $a_*$-Quiet Code $C \subseteq C_7^{\boxtimes n}$).**  
> For any $a_*$-quiet code $C \subseteq C_7^{\boxtimes n}$ ($L_C^{(a_*)}(y) \le 1$ for all $y$), let $K_C \in \mathbb{R}^{7^n \times |C|}$ be the submatrix of $K_{a_*}$ on columns $C$, $A_C := \frac{1}{v_*^n} K_C^\top K_C$, $\mathcal{M}_C := \frac{1}{v_*^n} K_C^\top D_L^{-1} K_C$, and $B_C := \frac{1}{v_*^n} K_{a_*} D_\sigma K_{a_*}$. Then:
> 1. **Exact Loewner Contraction:** $0 \preceq A_C \preceq \mathcal{M}_C \preceq I_{|C|}$, and $0 \preceq B_C \preceq I_{7^n}$.
> 2. **Exact Active-Toeplitz Fourier PSD Bound:** Conjugating $B_C \preceq I_{7^n}$ into Fourier space and restricting to the active subspace $\mathcal{A}_n \cup \{0\}$ yields:
>    $$\frac{1}{\vartheta_7^n}\,\bigl[\widehat{\sigma}(\xi - \eta)\bigr]_{\xi, \eta \in \mathcal{A}_n \cup \{0\}} \;\preceq\; \mathrm{diag}\!\Bigl(\frac{1}{\Phi_n(\xi)^2}\Bigr)_{\xi \in \mathcal{A}_n \cup \{0\}}.$$
>    *(Notice that off-diagonal entries $\xi - \eta$ reach into the stop-band $\mathcal{Z}_n$ whenever $\xi_j - \eta_j \equiv \pm 3 \pmod 7$, directly coupling active diagonal weights $\Phi_n(\xi)^{-2}$ to stop-band amplitudes $\widehat{\sigma}(\zeta)$!)*

**Proof (2 lines):** Since $0 < L_C(y) \le 1$ on $\operatorname{supp}(K_C)$, $D_L \preceq I \implies D_L^{-1} \succeq I \implies A_C \preceq \mathcal{M}_C \preceq I_{|C|}$ (as $\mathcal{M}_C$ is a symmetric Markov matrix). Since $B_C$ and $A_C$ share all nonzero eigenvalues, $B_C \preceq I_{7^n}$; Fourier conjugation turns $K_{a_*}$ into $v_*^n \mathrm{diag}(\Phi_n)$ and $D_\sigma$ into $7^{-n}[\widehat{\sigma}(\xi-\eta)]$, with $\frac{v_*^n}{7^n} = \vartheta_7^{-n}$. $\square$

---

### 2.6 Honest Resolution of `L1.1'(a)`: Exact Numerical Stress-Test ($n = 1 \dots 10$) & Sharpened Open Lemma `A2-O1`

Running exact $B_n$-invariant Delsarte LPs up to $n = 10$ (including the exact real-code spectral cap $0 \le \widehat{p_C}(\xi) \le |C|$!) exposed the **exact truth** about `L1.1'(a)`:

| Test Regime in Exact $B_n$ LP ($n = 1 \dots 10$) | Observed $\max \sum_{\mathcal{A}_n} |\psi|^2$ Scaling | Dominant Active Shell | Diagnosis |
|---|---|---|---|
| **Tight $|C| = 0.9\,\vartheta_7^n$ ($\epsilon_n n = 0.105$)** | `0.1032 (n=1) -> 0.1190 (n=10)` (saturates $\approx 1.19(1 - |C|/\vartheta_7^n)$) | `(0, 1, 7, 0)` / `(0, 2, 7, 0)` | Small when $\epsilon_n n \ll 1$, **not** applicable when $\epsilon_n n \to \infty$! |
| **Moderate $|C| = 0.5\,\vartheta_7^n$ (NO `Thm V1` pin)** | `0.5019 (n=1) -> 0.5106 (n=10)` (flat/slow rise!) | `(0, 4, 6, 0)` ($\in \mathcal{A}_n^{\mathrm{cap}}$!) | **`[FALSIFIED]`:** 2-pt Delsarte alone does NOT kill $\mathcal{A}_n^{\mathrm{cap}}$ when $1 - |C|/\vartheta_7^n = \Omega(1)$! |
| **Unconstrained $\max \sum_{\mathcal{A}_n \cup \{0\}} |\psi|^2$** | `0.9787^n` ($n = 1..7$) $\to$ `0.8429 (n=8) -> 0.8273 (n=9) -> 0.8110 (n=10)` | `(0, 3, 6, 0)` balanced by `(8, 0, 0, 1)` ($n_3=1$!) | Decays every step ($\sim 0.981^n$), ONLY slowed at $n \ge 8$ by low-weight $n_3 = 1$ modes! |
| **$|C| = 0.5\,\vartheta_7^n$ WITH `Thm V1` $\alpha_1$ Pin (`99% max`)** | **`0.4752 (n=2) -> 0.4552 (n=4) -> 0.4284 (n=6) -> 0.4094 (n=8)`** | Monotone decay! | **Breakthrough Signal:** `Thm A2-4` kills the $n_3 = 1$ counterbalance needed to satisfy Face-Contact Law $\mathbb{E}[\sin^2] \le 0.25$ against $\min_{\mathcal{A}_n^{\mathrm{cap}}} \sin^2 = 0.382644$! |
| **Real Block Powers `(10)^m`, `(108)^m`, `(367)^m`** | **`0.9517^n`, `0.9523^n`, `0.9519^n`** (exact exponential decay!) | `A1 -> 0`, `A_cap -> 0` | Every real constructive block power already satisfies $|\mathrm{mixed\_A}(1)|/\rho_S \le 0.952^n \to 0$! |

**Why `Thm V1`'s $\alpha_1$ Pin + Face-Contact Law Crushes $\mathcal{A}_n^{\mathrm{cap}}$ (Plain English):**
Every active mode in the surviving High-$\pm 2$ Active Cap $\mathcal{A}_n^{\mathrm{cap}}$ has $\frac{1}{n}\sum_j \sin^2(\frac{\pi\xi_j}{7}) \ge 0.62599 \sin^2(\frac{2\pi}{7}) = \mathbf{0.382644}$, strictly exceeding our proved Face-Contact ceiling $\mathbb{E}_{|\psi|^2}[\frac{1}{n}\sum_j \sin^2(\frac{\pi\xi_j}{7})] \le \mathbf{0.250000}$ (`Thm H1.1(4)`). The *only* way the bare $B_n$ LP at $n = 8, 9, 10$ kept $\sum_{\mathcal{A}_n^{\mathrm{cap}}} |\psi|^2 \approx 0.51$ was by parking counterbalancing mass on low-weight $n_3 = 1$ stop-band modes like `(n-1, 0, 0, 1)` (where $\sin^2 \approx 0$). **Theorem A2-4** proves that on any extremal quiet code (`\alpha_1 \to 0.498643`), those exact $n_3 = 1$ modes are annihilated!

> **Open Lemma A2-O1 (`[OPEN LEMMA]` — Sharpened Replacement for `L1.1'(a)`):**  
> Using Theorems A2-1, A2-2, A2-3, A2-4, and the exact $T_\rho$ noise-stability family $\sum_\xi \prod_j (\cos^2\frac{\pi\xi_j}{7} + \rho\sin^2\frac{\pi\xi_j}{7})|\psi(\xi)|^2 \ge (\frac{3+\rho}{4})^n$ ($\rho \in [-1, 1]$), prove that on every extremal quiet sequence $C_n^{\mathrm{ext}}$ at $a_*$:
> $$\sum_{\xi \in \mathcal{A}_n^{\mathrm{cap}}} |\psi(\xi)|^2 \;=\; o(1) \qquad \text{AND} \qquad \bigl|\mathbb{E}_{y,z}\bigl[F_{\mathcal{A}^{\mathrm{cap}}}^3\bigr]\bigr| \;=\; o(\rho_S).$$
> *(By Theorem A2-1 and Theorem A2-2, this immediately yields $|\mathrm{mixed\_A}(1)| = o(\rho_S)$ and $\mathrm{pure\_Z3}(1) = +\rho_S(1 - o(1))$!)*

---

## §3. Attack on `L1.1'(b)` & `R2-A`: The `(367)^m` Anti-Mirage Test, Symmetrized Chiral Triangle, & Entangled $n_3 \ge 2$ Lock

### 3.1 Exact Block-Power Tomography on Real $C_7^{\boxtimes 2..5}$ Crystals (`[PROVED — EXACT COMPUTATION]` & Anti-Mirage Catch #2!)

Because $F_{C^{\times m}}(y, z) = \prod_{r=1}^m F_C(y^{(r)}, z^{(r)})$ and $\{0\} \cup \mathcal{A}_{nm} = (\{0\} \cup \mathcal{A}_n)^m$ factorizes identically across Cartesian powers, we computed the **exact all-$m$ asymptotics** of `pure_Z3(1)`, `mixed_A(1)`, and $\mathcal{T}_3^{\Delta,\mathrm{sym}}$ for our actual record crystals `(C_7^2 (10))^m`, `(C_7^4 (108))^m`, and `(C_7^5 (367))^m` vs. `I_5^m` on $C_5$:

| Code Family ($m \to \infty$) | Rate $|C|^{1/n}$ | $\rho_S^{1/n}$ | $\bigl(\frac{\|F_{\mathcal{A}}\|_2^2}{\rho_S}\bigr)^{1/n}$ | $\bigl(\frac{|\mathbb{E}[F_{\mathcal{A}_0}^3]|}{\rho_S}\bigr)^{1/n}$ | $\frac{\mathrm{pure\_Z3}(1)}{\rho_S}$ ($D \approx 100$) | Chiral $\mathcal{T}_3^{\Delta}([n]; 1)^{1/n}$ (vs. $\rho_S^{3/n}$) | $\alpha_1^{(Z)}$ (vs. `0.4986`) & $\max L_C^{(a_*)}$ |
|---|---:|---:|---:|---:|---:|---:|---|
| **`(C_7^2 (10))^m`** | `3.162278` | `0.903508` | `0.951659` | `0.935280` | `+0.6565` ($D=40$) $\to +1$ | `0.699854` (`< 0.7376`) | $\max L > 1$ |
| **`(C_7^4 (108))^m`** | `3.223710` | `0.921060` | `0.952326` | `0.926004` | `+0.9422` ($D=80$) $\to +1$ | `0.778739` (`< 0.7814`) | $\max L > 1$ |
| **`(C_7^5 (367))^m`** | **`3.257866`** | `0.930819` | **`0.951897`** | **`0.918238`** | **`+0.9786`** ($D=100$) $\to \mathbf{+1}$ | **`0.814828`** (**`> 0.8065`!**) | **`0.306760`** (`-0.1919` gap, **`98.34%` from $n_3=1$!**); $\max L = 1.2658^m$ |
| **`(C_5^2 (I_5))^m`** | `2.236068` | `0.894427` | `0.894427` | `0.800000` | `+0.9657` ($D=40$) $\to +1$ | N/A ($C_5$) | `0.188854` (`-0.3056` gap from $n_2=1$); $L \equiv 1$ |
| **Hypothetical $C_n^{\mathrm{ext}}(a_*)$** | **`3.317667`** | **`0.947905`** | $o(1)$ (Open `A2-O1`) | $o(1)$ (Open `A2-O1`) | **`+1 - o(1)`** | $\ge 0$ (`\rho_S^3 = 0.8517^n`) | **`0.498643` (`0` gap, $n_3=1$ KILLED!)**; **$L_C^{(a_*)} \le 1$ EVERYWHERE** |

**What This Table Proves Immediately (Plain English):**
1. **Why Qualitative `L1.1'(b)` Alone Is Dead:** Because `(C_7^5 (367))^m` ALREADY satisfies `\|F_A\|_2^2/\rho_S -> 0`, `pure_Z3(1) = +\rho_S(1 - o(1))`, and `T_3^{\Delta,\mathrm{sym}} \ge 0` (even exceeding $\rho_S^3$!), **no proof can refute `pure_Z3(1) = +\rho_S` + `T_3^{\Delta,\mathrm{sym}} \ge 0` qualitatively**!
2. **HOW `(367)^m` Cheated (And Why `C_n^{ext}(a_*)` Cannot!):** Look at `367`'s top Fourier shells:
   - `(1, 3, 0, 1)`: `8.75%`, `(1, 2, 1, 1)`: `4.67%`, `(1, 1, 2, 1)`: `1.91%`, `(2, 2, 0, 1)`: `1.67%` — **over 85% of `367`'s stop-band energy sits at $n_3 = 1$** (one single $\pm 3$ coordinate per 5D block)!
   - In `(367)^m`, those rigid 5D $n_3 = 1$ blocks generate `pure_Z3(1) = +\rho_S` via `(1, 2, -3)` (`+1.0000`) and paired `(2, 2, 3)` (`-0.6920`), **at the direct price of (a) `max L_C^{(a_*)} = 1.2658^m \to \infty` (violating quietness exponentially!), (b) $\alpha_1^{(Z)} = 0.3068 \ll 0.4986$ (`98.34%` of the gap caused by $n_3 = 1$!), and (c) Lovász-slice energy excess `1.0397^m` (violating $e^{o(n)}$ pinning!)**.
3. **Exact Symmetrized 7-Cycle Chiral Triangle Weights (`Micro-Fix #3` + Chair 6 `Note A`, Verified `< 1e-14`):**
   Applying Bonami–Beckner noise $T_{\rho_*}$ symmetrically to **all three slots** at $\rho_* = 1 - 2\delta_*(a_*) = 0.9567568736$ ($\delta_* = 0.0216215632$) yields the exact real 1D vertex table for $\mathcal{T}_3^{\Delta,\mathrm{sym}}(S; \rho; C_n) \ge 0$ (`(s_1, s_2, s_3) = (0, +3, -3)`):

| 1D Zero-Sum Triple | $c_{\mathrm{sym}}^\Delta(0, +3, -3)$ | Unshifted $\mathcal{K}_1$ | All-3-Slot $\mathcal{K}_{\rho_*}$ | Chiral $\mathcal{K}_1^{\Delta,\mathrm{sym}}$ | Chiral $\mathcal{K}_{\rho_*}^{\Delta,\mathrm{sym}}$ (`Note A`) | $C_6$ Chiral $\mathcal{K}_1^\Delta$ |
|---|---:|---:|---:|---:|---:|---:|
| `(0, 0, 0)` | `+1.000000` | `+8.000000` | `+8.000000` | `+8.000000` | `+8.000000` | `+8.000000` |
| `(1, -1, 0)` | `-0.392816` | `+6.493959` | `+6.390514` | `-2.550931` | `-2.510296` | `-2.000000` |
| `(2, -2, 0)` | `+0.341486` | `+3.109916` | `+2.949063` | `+1.061994` | `+1.007065` | `+2.000000` |
| `(3, -3, 0)` | `-0.448670` | `+0.396125` | `+0.364266` | **`-0.177729`** | **`-0.163435`** | **`0.000000`** |
| `(1, 1, -2)` | `+0.184986` | `+4.048917` | `+3.879710` | `+0.748993` | `+0.717692` | `-1.000000` |
| `(1, 2, -3)` | **`-0.166667`** | **`+1.000000`** | `+0.925961` | **`-0.166667`** | **`-0.154327`** | **`0.000000`** |
| `(2, 2, 3)` | **`-0.267313`** | **`-0.692021`** | **`-0.628400`** | **`+0.184986`** | **`+0.167979`** | N/A |
| `(3, 3, 1)` | **`+0.748993`** | **`-0.356896`** | **`-0.325349`** | **`-0.267313`** | **`-0.243685`** | N/A |

*(Remark on Anti-Mirage Catch #3: While $\mathcal{T}_3^{\Delta,\mathrm{sym}}(S; \rho_*; C_n) \ge 0$ is 100% exact and preserves every sign flip at $\rho_* = 0.956757$, we proved that the $L^2$ norm of the weighted noisy-sign density $P_{Y, Z_{\delta_*}}/U$ still blows up as `1.033119^n` at $\delta_*$ — its $L^2$ threshold sits at $\delta_{L^2} = 0.052256$, $\rho_{L^2} = 0.895488$, where $\mathcal{K}_{\rho_{L^2}}(2,2,3) = -0.5432$ and $\mathcal{K}_{\rho_{L^2}}(3,3,1) = -0.2836$ STILL remain deeply negative!)*

---

### 3.2 Exact Real-Space Anatomy of `R2-A` (Sparse $\le 0.6461^{n/2}$ Lovász Half-Slices & Boundary Pair Shell)

Inspecting Chair 3's sparse half-slice functional (`Thm 2.3(2)` + `Thm R2B-2.1(3)`) directly on $C_7^{\boxtimes n}$ yielded **two sharp new exact real-space laws** (`[PROVED — ZERO-COMPUTER, ALL-n]`):

1. **Exact Multiplicity-1 Sharpness of the `0.6461^{n/2}` Support Sparsity:**  
   Split $[n] = S \sqcup T$ ($|S| = r = \theta n$, $|T| = m = (1-\theta)n$). For a random $y' \in \mathbb{Z}_7^m$, the expected number of typical codewords $(v, x') \in C_n^{\mathrm{ext}}$ with $h(x', y') = p_* m$ is
   $$\mathbb{E}_{y'}\bigl[\#\{(v, x') \in C_n^{\mathrm{ext}} : h(x', y') \approx p_* m\}\bigr] \;=\; |C_n^{\mathrm{ext}}|\cdot \frac{v_*^m a_*^{-p_* m}}{7^m} \;=\; \Bigl(\frac{\vartheta_7}{a_*^{p_*(1-\theta)/\theta}}\Bigr)^r e^{-o(n)}.$$
   At $\theta = 1/2$, this equals **$4.522585^{n/2} = (0.646084 \times 7)^{n/2}$**, matching `Thm 2.3(2)`'s upper bound **to the exact exponent**! Because the average fiber size $|C_{x_S = v}| = (\vartheta_7^2 / 7)^{n/2} = 1.572417^{n/2}$ hits the typical $y'$-sphere with probability $0.410955^{n/2}$ (product $0.64619^{n/2} \to 0$), **almost every active prefix $v \in \operatorname{supp}(u^{\mathrm{typ}}(y'))$ is carried by $e^{o(n)}$ (typically a single) suffix $x'$**, with flat amplitude $u_v^{\mathrm{typ}}(y') \approx a_*^{p_* m}$!
   - **As $\theta \to 1^-$ ($r = (1-\eta)n, m = \eta n$):** $|\operatorname{supp}(u^{\mathrm{typ}}(y'))| \approx \vartheta_7^r \cdot 1.363182^{\eta n}$ — the slice support approaches an **almost-independent set of size $\vartheta_7^r$**, perturbed only by a tiny $1.3632^{\eta n}$ edge excess from codewords sharing close $T$-suffixes!
2. **Exact Real-Space Boundary-Pair Formula for Lovász-Slice Energy (`Thm R2B-2.1(3)`):**  
   Expanding $\mathbb{E}_{y'}[u^{(a_*)}(y')^\top L_{a_*}^{\otimes r} u^{(a_*)}(y')]$ in real space gives an exact pair sum over codewords with **zero distance-2 jumps inside $S$** and **zero distance-3 jumps anywhere**:
   $$\frac{1}{|C|}\,\mathbb{E}_{y'}\bigl[u^{(a_*)}(y')^\top L_{a_*}^{\otimes r} u^{(a_*)}(y')\bigr] \;=\; \frac{1}{7^m} \sum_{d \in \{-1,0,1\}^r \times \{-2,-1,0,1,2\}^m} p_C(d)\, a_*^{n_1(d_S)}\, Z_m(d_T) \;=\; \vartheta_7^{-m}\, e^{-o(n)} \;=\; (0.301417)^m e^{-o(n)}.$$
   Since the self-word ($d = 0$) contributes only $(\frac{1+2a_*^2}{7})^m = 0.230851^m \ll 0.301417^m$, **100% of the Lovász-slice energy must come from nonzero pairs $(x_0, x_1) \in C^2$ whose $S$-coordinates stay strictly inside edges $\{-1,0,1\}^r$ while their $T$-coordinates carry at least one $\pm 2$ separator** — pinning the cross-cut boundary pair distribution across **every** bipartition $S \sqcup T = [n]$ simultaneously!

---

## §4. Mandatory 3-Control Calibration Matrix (Zero False Alarms!)

Every theorem and open bottleneck in Attack 2 is explicitly calibrated against ALL 3 golden infinite-dimensional controls plus our real `(367)^m` record crystal:

| Exact All-$n$ Diagnostic / Law | $C_5^{\boxtimes 2m}$ ($\Theta = \sqrt{5}$) | $C_6^{\boxtimes n}$ at $a_*$ (`B11`, $\Theta = 3$) | `Q(3/5) = 35/11` ($C_7$, Attainable) | `(C_7^5 (367))^m` ($C_7$, Attainable) | Hypothetical $C_n^{\mathrm{ext}}(a_*)$ ($C_7$, $\vartheta_7$) |
|---|---|---|---|---|---|
| **Lovász-vs-$S$ $\min_{k \in \mathcal{A}_1} \frac{\lambda_1(k)}{b_1(k)}$ (`Thm A2-2`)** | `1.0557 > 1` ($\mathcal{A}_n^{\mathrm{cap}} = \emptyset$!) | `1.0000` (at $a = 1/2$; $b_1(3) = 0$) | `0.9685`, but $\Delta_\vartheta = 1.0427^n$ | `0.9685`, $\Delta_\vartheta = 1.0952^m$ | **`0.9685` ($\mathcal{A}_n^{\mathrm{cap}}$ sole active window; $\mathcal{A}_n^{(1)}$ dead!)** |
| **$\alpha_1^{(Z)}$ Ceiling & $n_3=1$ Kill (`Thm A2-4`)** | $\alpha_1 \le 0.4944$ (`I_5^m` at `0.1889`; random-tree kills $n_2=1$) | $\alpha_1 \le 0.5000$ (at $1/2$; $C_6$ at $a_*$ has $\lambda_1(3) < 0$!) | $\lambda_1^{(3/5)}(3) = -0.0812 \neq 0$ (NO stop-band zero!) | `0.3068` (`-0.1919` gap, **`98.34%` on $n_3 = 1$!**) | **`0.498643` EXACT (`0` gap $\implies n_3 = 1$ KILLED!)** |
| **Pointwise Quietness & Contraction (`Thm A2-5`)** | $L \equiv 1$ (`I_5^m`), $B_C \preceq I$ | $L \le 1$ at $a_*$, headroom `+0.0535` | $L^{(3/5)} \le 1$, headroom **`+0.0239`** | **FAILS:** $\max L^{(a_*)} = 1.2658^m$ | **$L^{(a_*)} \le 1$ EVERYWHERE, headroom `<= 0`!** |
| **2-Step $\pm 3$ Chiral Bridge (`Thm V1` + `H2-R1`)** | $\beta_3 \equiv 0$ (no $\pm 3$ coords!) | Achiral: $|I_6(3)| = 4$, $(0,3,-3)$ collapses to 2 pts! | $\beta_3 = 8.48\%$, bridge `+0.1572`, outer-active shell ($p_3 = 0$) | Non-quiet ($\max L > 1$) | **$\beta_3 = 7.86\%$, chiral $I_7(\pm 3) = \{-2,1,2\}$, bridge `+0.1675`, stop-band shell ($p_3 = 0.230$)!** |
| **Symmetrized Chiral Triangle $\mathcal{T}_3^{\Delta,\mathrm{sym}}$ (`Note A`)** | No $\pm 3$ wrap; balanced `(-0.618)^2(+1.618)^2 = +1` | `(3,-3,0)` & `(1,2,-3)` vanish identically (`0.0000`)! | Unsuppressed $\Delta_\vartheta = 1.0427^n$ leaves `mixed_A` free | Satisfied using $n_3 = 1$ crystal blocks | **Must satisfy $\mathcal{T}_3 \approx +\rho_S$ AND $\mathcal{T}_3^{\Delta,\mathrm{sym}} \ge 0$ using ONLY entangled $n_3 \ge 2$ modes!** |

---

## §5. Sharpened Top-Down Proof Tree & Exact Open Bottlenecks (`A2-O1`, `A2-O2`, `A2-O3`)

```text
[TARGET]  Exact Theta(C_7) < vartheta(C_7)   (100% Direct Classical C_7^{box n}, All n -> infty)
   |
   +-- [PROVED — P1.1, Thm V1, Thms A2-1..A2-5, Thm R2B-2.1, Thm H2-R1]
   |     If Theta(C_7) = vartheta(C_7), then C_n^{ext} (|C_n^{ext}| = vartheta_7^n e^{-eps_n n}, L_C <= 1) MUST obey:
   |       (1) Universal Inner-Active & Dead-Shell Kill: sum_{A_n \ A_n^{cap}} |psi|^2 <= e^{-c n}  [Thm A2-2]
   |       (2) Load Flattening: E_{P_Y}[L_C(Y)] <= exp(-c eps_n n / ln(1/eps_n)) -> 0                [Thm A2-3]
   |       (3) Single-Stop-Band (n_3 = 1) Annihilation & Exact alpha_1 = 0.498643                    [Thm A2-4]
   |       (4) Exact Quiet Operator Contraction: 0 <= (1/v_*^n) K_{a_*} D_sigma K_{a_*} <= I_{7^n}    [Thm A2-5]
   |       (5) Exact Boolean 3-Wave Reduction: pure_Z3(1) + pure_A3(1) + 3E[(1-rho_S-F)F_A^2] = +rho_S(1-O(rho_S)) [Thm A2-1]
   |       (6) Symmetrized Chiral Triangle T_3^{Delta,sym}(S; rho; C_n) >= 0 (Note A exact table)    [Thm P1.6]
   |       (7) Sparse Lovasz Half-Slices (4.5226^{n/2}, O(1) mult, e^{o(n)} Lovasz energy, <= 0 headroom) &
   |           3-word chiral bridge H(X_1 | X_0, X_2)/n >= +0.167519 across I_7(+-3) = {-2, 1, 2}.   [Thm R2B-2.1, H2-R1]
   |
   +-- [OPEN BOTTLENECK A2-O1 — Sharpened L1.1'(a)]  (Active-Cap & Pure-Active-Cube Kill)
   |     Prove via Thm A2-4 (n_3=1 kill) + Face-Contact Law (E[sin^2] <= 0.25 vs >= 0.3826 on A_n^{cap}) +
   |     full T_rho stability that sum_{A_n^{cap}} |psi|^2 = o(1) AND |E[F_{A^{cap}}^3]| = o(rho_S).
   |     ==> Locks pure_Z3(1) = +rho_S(1 - o(1)) purely onto entangled n_3 >= 2 stop-band modes!
   |
   +-- [OPEN BOTTLENECK A2-O2 — Sharpened L1.1'(b)]  (Entangled n_3 >= 2 Pure-Z_n^3 + Chiral Triangle Obstruction)
   |     Prove that NO a_* -quiet {0,1}-code with n_3 = 1 KILLED (Thm A2-4) and B_C <= I (Thm A2-5) can
   |     simultaneously achieve pure_Z3(1) = +rho_S = +0.947905^n AND T_3^{Delta,sym}(S; rho) >= 0 using
   |     ONLY entangled n_3 >= 2 stop-band triples (where (1,2,-3) flips +1 -> -1/6 and (3,3,1) stays -0.2673!).
   |     *Must fail on C_5's random-prefix-tree quiet code (balanced (-0.618)^2(+1.618)^2 = +1, no +-3 wrap)!*
   |
   +-- [OPEN BOTTLENECK A2-O3 — Sharpened R2-A / L2.2']  (Real-Space Sparse Boundary-Pair & 3-Word Chiral Lock)
         Prove that no a_*-quiet code can simultaneously realize (i) flat multiplicity-1 sparse slices of size
         4.5226^{n/2} with boundary-pair Lovasz energy 0.301417^{n/2} (zero clique-suffix headroom <= 0) AND
         (ii) the 3-word chiral wrap-around shell p_C^{(3)} ~ 0.47395^{2n} with +0.167519 bridge entropy and
         zero 3-word edge violations (d_1 + d_2 not in E) — cleanly separating a_* from Q(3/5) = 35/11!
```

---

## §6. Direct Cross-Pollination to Attacks 1 & 3 (And the Exact Surviving Physical Picture If $\Theta(C_7) = \vartheta(C_7)$)

1. **Direct Bridge to Attack 1 (`infdim-geometer` — 7-Layer All-Axis Slicing & $d_7 = 3$ Shortcuts):**  
   Our **Theorem A2-4** proves that on any capacity-achieving quiet code, forcing $\alpha_1 \to 0.498643$ kills the **single-axis stop-band ($n_3 = 1$) shell** — the exact Fourier dual of decoupled 1-axis/5D-block crystal layers (which caused `98.34%` of `(367)^m`'s $\alpha_1$-deficit!). Thus stop-band correlations are **forced to entangle multiple coordinate axes simultaneously ($n_3(\xi) \ge 2$)** — the exact Fourier mirror of Attack 1's simultaneous multi-axis $7 \times 7$ slice grids and non-commuting 7-loop holonomies $[\mathcal{L}_i, \mathcal{L}_j]$!
2. **Direct Bridge to Attack 3 (`exact-value-theorist` — Rigorous Interpolation, Hard-Cube Physics, & Non-Periodic Packings):**
   - **Fourier Diagnosis of the Mod-5 Frozen-Crystal Reset Anomaly:** Why does `367` beat $\vartheta_7$ between $d = 1$ and $d = 5$ (`(367/3)^{1/4} = 3.3257 > \vartheta_7`) yet crash at $d = 6$? Our exact tomography reveals that `367` is a rigid **$n_3 = 1$ Bragg crystal** (`(1,3,0,1)` carries `8.75%` of its $S$-energy, forcing $\max L^{(a_*)} = 1.2658 > 1$ and $\alpha_1 = 0.3068 \ll 0.4986$!). Any non-periodic $n \to \infty$ packing mechanism in Attack 3 (recursive 7-layer aperiodic gluing, template + Rödl nibble + absorption, or continuous-torus Bohr shifts on $(\mathbb{R}/3.5\mathbb{Z})^n$) can only climb past `3.258841` toward $\vartheta_7$ if it **melts all $n_3 = 1$ crystal Bragg peaks into an entangled $n_3 \ge 2$ liquid**!
   - **Ready-Made PSD Kernel for Rigorous Guerra–Toninelli / Franz–Leone Interpolation:** Our **Theorem A2-5** (`0 <= (1/v_*^n) K_{a_*} D_\sigma K_{a_*} <= I_{7^n}`) and **Theorem A2-4** (exact positive Fourier-defect decomposition of $\alpha_0, \alpha_1$) provide exact PSD overlap matrices natively on $C_7^{\boxtimes n}$ (and lift verbatim to $(\mathbb{R}/3.5\mathbb{Z})^n$ via the continuous piecewise kernel $\kappa_{a_*}$) that explicitly feel 2-step $\pm 3$ wrap-around!
3. **Honest Physical Anatomy If $\Theta(C_7) = \vartheta(C_7)$ Is Actually True:**  
   If all three bottlenecks `A2-O1..A2-O3` fail because $\Theta(C_7) = \vartheta(C_7)$, then **Theorems A2-1–A2-5** + `Thm V1` + `Thm R2B-2.1` uniquely pin down the **only** possible high-dimensional phase: a **non-Perron, multi-axis entangled ($n_3 \ge 2$) chiral hard-cube liquid** with zero $n_3 = 1$ Bragg peaks, zero low-$\pm 2$ active spectrum, flattened observer load $\mathbb{E}_{P_Y}[L_C(Y)] \to 0$, frozen pair distances $(36.30\%, 49.86\%, 13.84\%)$, `+0.167519` chiral bridge entropy across $I_7(\pm 3)$, multiplicity-1 sparse Lovász half-slices of size $4.5226^{n/2}$ with zero clique headroom, and pure-$n_3 \ge 2$ 3-wave condensation achieving `+\rho_S` while obeying every symmetrized 7-Cycle Chiral Triangle inequality $\mathcal{T}_3^{\Delta,\mathrm{sym}} \ge 0$!
