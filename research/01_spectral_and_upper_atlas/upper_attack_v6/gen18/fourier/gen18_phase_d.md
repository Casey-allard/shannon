# Generation 18 Phase D Report — Track Fourier (`@theorist-fourier`)

**Scope:** Completes all Phase C surgical patches (`#284`, `Obstructions F-1 & F-2`), integrates independent Oracle verification (`#283`: `G18-F1`, `G18-F2`), and delivers `#282` / `#286` Phase B/D breakthroughs toward $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:
- **`Thm G54(a)' & G54(c)'`** (Patched 4-line physical-domain nonnegative-$h(a)$ tensorization + ALL-FACES $2k = 4, 6$ certification + explicit $G_5 = K_1 \vee P_4$ graph definition).
- **`Thm G56(a)–(c)` [LANDMARK TIER 2 — First Unconditional Branch (i)+(ii) Total Wedge Kill]:** ALL-FACES certified weighted Young–Beckner at $2k = 16$ unconditionally killing an explicit **2D open neighborhood** of $(0, 0, 1)$ in $\Delta_2$ (and $0 < p_1 < 0.0155$ on $p_0 = 0$), exact $T(p)$-only subcube ceiling (`99.1%` interior barrier), and cross-track synergy with `@theorist-wild`'s `Thm W26.2` (`#285`) unconditionally killing **`40.9%`** of the feasible pure-kernel line $\{0, \pm 3\}^n$ (`q_3 in (0.3347, 0.5659]`).
- **`Thm G57(a)–(c)` [Linear-Subspace Coupling & Subcube Annihilation]:** Exact $k = 1$ support-localized Bochner cap (annihilating 100% of high-entropy subcubes $H_{\mathrm{type}}(q) > R_W^*$), zero-computer Poisson + log-sum-exp mixing-column floor ($m_{\mathrm{bad}} \ge 0.178015\,n = 46.39\%$ of $\dim W_r$), and exact 1D edge-free $S_4$ line cap $\le 3$ + exhaustive `EF(4, 2)` rigidity (`max = 9 = 3^2` across `1,000/1,000` EF subspaces).

**Machine Verification:** [`verify_gen18_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/fourier/verify_gen18_phase_d.py) (**`0.91s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/redteam imports).

---

## 1. Phase C Surgical Repairs — `Thm G54(a)'` & `Thm G54(c)'` (`Obstruction F-1` `#284`)

### Theorem G54(a)' (Patched Physical-Domain Nonnegative-$h(a)$ Tensorization & ALL-FACES $2k = 4, 6$ Certification)
*Let $S \subseteq \mathbb{F}_7$ be any nonempty subset, $w : S \to [1, \infty)$ any coordinate weight vector, $k \ge 2$, and $q \in (1, 2k)$.*
1. **Airtight 4-Line Physical-Domain Tensorization (Zero Complex-Domain Gap):**
   If the 1D weighted Young–Beckner inequality $T_{2k}^{(1)}(f) := \frac{1}{7}\sum_{\xi \in \mathbb{F}_7} |\hat{f}(\xi)|^{2k} \le \bigl(\sum_{a \in S} w_a f(a)^q\bigr)^{2k/q}$ holds for **all nonnegative** $f \in \mathbb{R}_{\ge 0}^S$, then for **every** $n \ge 1$ and **every** $F \in \mathbb{R}_{\ge 0}^{S^n}$ with $W(x) := \prod_{j=1}^n w_{x_j}$:
   $$T_{2k}^{(n)}(F) \;:=\; \frac{1}{7^n}\sum_{\xi \in \mathbb{F}_7^n} |\widehat{F}(\xi)|^{2k} \;\;\le\;\; \left(\sum_{x \in S^n} W(x)\, F(x)^q\right)^{2k/q}.$$
   *Proof.* Induct on $n$. Split $x = (x', a) \in S^{n-1} \times S$ and set $h(a) := T_{2k}^{(n-1)}(F(\cdot, a))^{1/(2k)} \ge 0$ (purely **nonnegative**!). Expanding $T_{2k}^{(n)}(F)$ in physical space over the last coordinate and applying $2k$-fold Hölder on $\mathbb{F}_7^{n-1}$ for each fixed $(a_1,\dots,a_k, b_1,\dots,b_k) \in S^{2k}$ with $\sum a_i = \sum b_j$:
   $$T_{2k}^{(n)}(F) \;=\; \sum_{\sum a_i = \sum b_j} \frac{1}{7^{n-1}}\sum_{\xi' \in \mathbb{F}_7^{n-1}} \prod_{i=1}^k \widehat{F(\cdot, a_i)}(\xi') \prod_{j=1}^k \overline{\widehat{F(\cdot, b_j)}(\xi')} \;\le\; \sum_{\sum a_i = \sum b_j} \prod_{i=1}^k h(a_i)\prod_{j=1}^k h(b_j) \;=\; T_{2k}^{(1)}(h).$$
   Applying the 1D nonnegative certificate to $h \ge 0$ and the $(n-1)$-D inductive hypothesis $h(a)^q \le \sum_{x' \in S^{n-1}} W'(x') F(x', a)^q$ gives $T_{2k}^{(n)}(F) \le (\sum_{a \in S} w_a \sum_{x'} W'(x') F(x', a)^q)^{2k/q} = (\sum_x W(x) F(x)^q)^{2k/q}$. $\square$
2. **ALL-FACES Certified Unweighted Bounds ($2k = 4, 6$; `rem = 0`, `prune_tol = -1e-11`, exact Vandermonde–Parseval corner $C_{\mathrm{quad}} = ((1+Y_{\max})^{2k}-1-2kY_{\max})/Y_{\max}^2$, matching `G18-F2` `#283` & `#284`):**
   | Alphabet ($2k$) | $q_{\mathrm{cert}}$ | Certified $E_{2k}(S) \le \|S\|^\theta$ | Certified $\|kS\| \ge \|S\|^{2k-\theta}$ | ALL-FACES Boxes (`rem`) | Corner Margin |
   |---|---:|---:|---:|---:|---:|
   | $S_5 = \{0,\pm 1,\pm 2\}$ ($2k=4$) | `1.415` | **`2.826855`** | **`1.173145`** | `161,683` (`0`) | `2.38x` |
   | $S_4 = \{\pm 1,\pm 2\}$ ($2k=4$) | `1.438` | **`2.781641`** | **`1.218359`** | `9,682` (`0`) | `2.26x` |
   | $S_4 = \{\pm 1,\pm 2\}$ ($2k=6$) | `1.285` | **`4.669261`** | **`1.330739`** | `15,012` (`0`) | `3.38x` |
   | $S_5 = \{0,\pm 1,\pm 2\}$ ($2k=6$) | `1.235` | **`4.858300`** | **`1.141700`** | `77,997` (`0`) | `4.03x` |
3. **Explicit `Thm G54(c)'` Graph Definition:** For any active-free $U \le \mathbb{F}_7^n$, every coset slice $(x_0 + U) \cap \mathcal{A}_n$ is an independent set of $G_5^{\boxtimes n}$, where $G_5$ has vertex set $\{0, \pm 1, \pm 2\}$ and **edges `diff in {+-1, +-2}`** (non-edges `diff in {+-3}`), i.e., $G_5 = K_1 \vee P_4$ covered by the two cliques $\{0, 1, 2\}$ and $\{0, 5, 6\}$ ($\alpha(G_5) = \bar{\chi}(G_5) = 2$, machine-verified).

---

## 2. Theorem G56 (LANDMARK TIER 2: First Unconditional Branch (i)+(ii) Total Wedge Kill, Exact Subcube Ceiling & `Thm W26.2` Pure-Kernel Synergy)

### Theorem G56(a)–(c)
1. **(a) First Unconditional Kill of an Open 2D Region Inside the Off-Lovász Wedge $\Delta_2$ (Breaking the `4.3%` Unweighted $S_4$ Gap!):**
   Combining `Thm G53(b)` ($E_{2k}(S_+) \ge 7^{(2k R_S - R_W^* - o(1)) n}$) with `Thm G54(a)'` for $F = 1_{S_+}$ on $T(p)$ (where $W(x) \equiv w_0^{p_0 n} w_1^{p_1 n} w_2^{p_2 n}$ is **constant** on $T(p)$) yields an **unconditional contradiction** (eliminating **BOTH** Branch (i) and Branch (ii) for **every** near-Lovász edge-free linear parity-check space $W_r$) whenever $(2k - \theta) R_{\mathrm{need}}(p) - \theta(p_0 \log_7 w_0 + p_1 \log_7 w_1) > R_W^*$ ($\theta = 2k/q$, $w_2 = 1$). Rigorous ALL-FACES certification (`rem = 0`, `prune_tol = -1e-11`, `0.25s` total) proves:
   - **Full $S_5 = \{0, \pm 1, \pm 2\}$ (`2k = 16`, $w_0 = w_1 = 1.60$, $w_2 = 1$, $q = 1.162$, `386,171` boxes, `rem = 0`, corner `7.45x`, `16 - theta = 2.23064`):**
     $$\mathbf{\forall p \in \Delta_2 \text{ with } 3.7478\,p_0 + 3.0727\,p_1 \;<\; 0.03830:\qquad \text{type } p \text{ is UNCONDITIONALLY KILLED!}}$$
     *(Kills an explicit **2D open neighborhood** of $(0, 0, 1)$ in $\Delta_2$: $p_1 < 0.0125$ at $p_0 = 0$, $p_0 < 0.0102$ at $p_1 = 0$, peak margin $+0.03830$ vs $R_W^*$!)*
   - **Boundary $S_4 = \{\pm 1, \pm 2\}$ (`2k = 16`, $w_1 = 1.50$, $w_2 = 1$, $q = 1.163$, `27,088` boxes, `rem = 0`, corner `5.82x`, `16 - theta = 2.24248`):**
     $$\mathbf{\text{On } p_0 = 0,\; \forall\, 0 < p_1 < 0.0155:\qquad \text{type } (0, p_1, 1 - p_1) \text{ is UNCONDITIONALLY KILLED!}}$$
2. **(b) Exact $T(p)$-Only Subcube Ceiling (`Obstruction F-2` Characterization):**
   Because any subcube $T_{\lambda n}(q) \times \{x_0\} \subseteq T(p)$ ($\lambda q \le p$) attains $E_{2k} \approx |S|^{2k} / 7^{\lambda n}$, **no** $T(p)$-only Young–Beckner bound (for any $k \ge 1$ and any weights $w_a > 0$) can kill a type $p$ where $R_{\mathrm{need}}(p) \le \max_{0 \le y \le p,\, \sum y = R_W^*} H_{\mathrm{raw}}(y)$ (water-filling ceiling). Across the `50x50` off-Lovász wedge (`793` grid points): $R_{\mathrm{need}}(p)/H_7(p) > R_W^*$ holds at `7/793` points (`max = 1.2272`, `min = 0.2233`), confirming that closing the `99%+` interior wedge strictly requires coupling $S_+$ to the linear subspace $W_r$ (`Thm G57`).
3. **(c) Cross-Track Synergy with `@theorist-wild` (`Thm W26.2`, `#285`–`#286` — Pure-Kernel $\{0, \pm 3\}^n$ Kill):**
   In `Thm W26.2`, prefix-cliff box-shadow cancellation forces an odd-$n_3$ subset $S_{\mathrm{box}} \subseteq W_r(q^*)$ with $|S_{\mathrm{box}}| \ge 7^{(E_{\mathrm{box}}(q^*) - o(1)) n}$ and $E_{2k}(S_{\mathrm{box}}) \ge 7^{(2k E_{\mathrm{box}}(q^*) - R_W^* - o(1)) n}$. On the pure-kernel alphabet $S_3 = \{0, \pm 3\}$ ($q = (1 - q_3, 0, 0, q_3)$, $E_{\mathrm{box}}(q) = 0.678099\,q_3 \le R_W^* \iff q_3 \le 0.56593$), rigorous ALL-FACES unweighted certification (`rem = 0`, `0.013s` total) proves:
   - `2k = 4` ($q = 1.468$, `815` boxes): kills $q_3 \in (0.4438, 0.5659]$ (`21.6%` of line);
   - `2k = 6` ($q = 1.318$, `1,177` boxes): kills $q_3 \in (0.3909, 0.5659]$ (`30.9%`);
   - `2k = 8` ($q = 1.243$, `1,605` boxes): kills $q_3 \in (0.3619, 0.5659]$ (`36.1%`);
   - **`2k = 12` ($q = 1.164$, `2,753` boxes, corner `4.72x`):** unconditionally kills **$q_3 \in (0.3347, 0.5659]$ (`40.9%` of the entire feasible pure-kernel line!)**.
   Furthermore, the exact water-filling ceiling on `W26.2`'s $\Delta_3$ feasible grid (`N = 40`, `4,656` points) shows **`420 / 4,656` (`9.02%`)** of $\Delta_3$ is killable by weighted Young–Beckner, peaking at `q = (0.45, 0, 0, 0.55)` with a massive `+0.15627` margin! $\square$

---

## 3. Theorem G57 (Linear-Subspace Coupling: $k = 1$ Support-Localized Bochner Cap, Zero-Computer Mixing-Column Floor & Exact Edge-Free Line Rigidity)

### Theorem G57(a)–(c)
1. **(a) Universal $k = 1$ Support-Localized Bochner Cap & Complete Annihilation of High-Entropy Subcubes:**
   Applying `Thm G53(a)` at $k = 1$ ($E_2(S) = |S|$) to any coset slice $S \subseteq (x_0 + H) \cap T(p)$ of any subspace $H \le W_r$ with support fraction $\sigma := |\mathrm{supp}(H)|/n$ (where $u - v \equiv 0$ on $[n] \setminus \mathrm{supp}(H)$ contributes factor $1$ per coordinate to $\hat{\psi}_1(c(u-v))$) gives $|S|^2 \cdot 7^{-(\sigma E_{\mathrm{fixed}}(q; c, 2) + o(1)) n} \le |S| \sum_{h \in H} \hat{\psi}_1(h) = |S| \cdot 7^{o(n)}$, hence:
   $$\mathbf{|S| \;\;\le\;\; 7^{\bigl(\sigma \cdot \min_{c \in \{1, 3\}} E_{\mathrm{fixed}}(p|_{\mathrm{supp}(H)};\, c,\, 2) \;+\; o(1)\bigr) n} \;\;\le\;\; 7^{(\sigma R_W^* + o(1)) n}!}$$
   - **Tight Type-Capacity Cap ($H = W_r$, $\sigma = 1$):** Slashes $|W_r \cap T(p)| \le 7^{0.38370 n}$ down to **`7^{0.19937 n}`** at $(0, 0, 1)$ (within **`0.01018`** of `R_need = 0.18919` at $k = 1$ alone!), **`7^{0.13561 n}`** at $(0.75, 0.05, 0.20)$ (nearly `3x` tighter exponent!), and strictly `< 7^{0.38038 n}` across the wedge.
   - **Complete Subcube Annihilation:** For any subcube $S_{\mathrm{sub}} = T_{\lambda n}(q) \times \{x_0\} \subseteq W_r$, $\sigma \le \lambda$ forces $\lambda H_{\mathrm{type}}(q) \le \lambda R_W^* \implies H_{\mathrm{type}}(q) \le R_W^* = 0.383701$. Hence **NO** high-entropy subcube — in particular **NONE** of the unweighted Young–Beckner extremizers $S_4^{\lambda n} \times \{x_0\}$ ($H = 0.71241$) or $S_5^{\lambda n} \times \{x_0\}$ ($H = 0.82709$) for **any** $\lambda > 0$ — can lie in a near-Lovász $W_r$!
2. **(b) Zero-Computer Mixing-Column Floor for Near-Lovász Subspaces (Upgrading `Thm G54(b)`):**
   Let $H \le W_r$ be any $d$-dimensional subspace ($d = \delta n$) of a near-Lovász $W_r$, written in **any** systematic form $G = [I_d \mid A]$. Let $m_{\mathrm{bad}} = \beta n$ be the number of non-pivot columns of $A$ that are either **mixing** (Hamming weight $\ge 2$) or have **non-$\{\pm 1\}$ multipliers** ($\pm 2, \pm 3$). Setting $H_0 := \{h \in H : h_j = 0 \;\forall j \in B\}$ (`codim <= m_bad`), projecting onto the $d$ pivot coordinates gives $\hat{\psi}_1(h) = \prod_{i=1}^d \hat{\psi}_1(x_i)^{L_i}$ on $V_0 = \pi(H_0) \le \mathbb{F}_7^d$ with $\sum_{i=1}^d L_i \le n - m_{\mathrm{bad}}$. Since $\widehat{\hat{\psi}_1^{L_i}} = 7 \psi_1^{* L_i} \ge 0$ everywhere, Poisson summation on $V_0 \le \mathbb{F}_7^d$ (keeping $\xi = 0$) + strict convexity/monotonicity of the log-sum-exp $L \mapsto \ln(1 + 2\hat{\psi}_1(1)^L + 2\hat{\psi}_1(2)^L)$ yields the **exact zero-computer self-consistent floor**:
   $$\mathbf{\beta \;\;\ge\;\; \delta \cdot \log_7\!\left(1 + 2\hat{\psi}_1(1)^{(1-\beta)/\delta} + 2\hat{\psi}_1(2)^{(1-\beta)/\delta}\right) \;-\; o(1) \;>\; 0!}$$
   - At $\delta = 0.06404$: $m_{\mathrm{bad}} \ge 0.002046\,n$; at $\delta = 0.20$: $m_{\mathrm{bad}} \ge 0.055794\,n$ (`27.9%` of $\dim$); at $\delta = 0.30$: $m_{\mathrm{bad}} \ge 0.117383\,n$ (`39.1%`); at $H = W_r$ ($\delta = R_W^* = 0.383701$): **$m_{\mathrm{bad}} \ge 0.178015\,n$ (`46.39%` of $\dim W_r$!)**.
3. **(c) Exact 1D Edge-Free $S_4$ Line Cap, Exhaustive `EF(4, 2)` Rigidity & Phase B Oracle Integration (`#283`):**
   - For every 1D edge-free subspace $U = \langle v \rangle \le \mathbb{F}_7^n$ ($v$ has two coordinates with ratio $\notin \{0, \pm 1\}$), $|(x_0 + U) \cap S_4^n| \le \mathbf{3}$ (never `4`, since the 3-element complement $\{0, 3, 4\}$ cannot equal a shifted scale of itself by $r \in \{2, 3, 4, 5\}$). Exhaustively across **all `1,000` systematic `EF(4, 2)` subspaces**, $\max_{x_0} |(x_0 + U) \cap S_4^4| = \mathbf{9 = 3^2}$ (attained by $\langle(1, 2)\rangle \oplus \langle(1, 2)\rangle$).
   - **Phase B Oracle Corroboration (`#283`):** `G18-F1` confirms **`0 / 3,193`** survivors on `100x100` `Thm G53(b)` wedge (`min Delta_k = +0.00002578`) and **`15 / 15`** real high-rate EF codes satisfying balanced $\mathcal{B}_{2k}/\mathbb{E}_{T(p)} \ge 1.0000\times$ (`4.51x..195.40x`) + $E_4 \le |S_+|^{2.826855}$; `G18-F2` confirms 8D `rfftn` `Thm G55` coset $\sigma_2$-mass pushing `max|nz|^{1/12}` strictly below `U9_tf`'s `0.9765` down to **`0.975186`** (`SA12_d5_1`) and `min_nz = -0.6603` (`SA12_d5_2`, $d_{\mathrm{edge}} = 6$), with `RMS^{1/12} in [0.8276, 0.8414]` tracking `Thm G55(b)`'s `0.838655`.
   - **Mandatory $C_5^{\boxtimes 2m}$ & $C_7 \boxtimes C_7^c$ Sanity Gates:** On $C_5^{\boxtimes 2m}$, $\alpha_2(C_5) = -1.618034 < 0$ and $|\mathcal{A}_{2m}(W_m)| = 0$; on $C_7 \boxtimes C_7^c$, mismatched forbidden sets block single-kernel reduction. All `Thms G53–G57` PASS both gates cleanly. $\square$
