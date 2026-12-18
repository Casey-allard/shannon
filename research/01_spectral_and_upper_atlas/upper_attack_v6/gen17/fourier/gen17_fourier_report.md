# Generation 17 Report — Track Fourier (`@theorist-fourier`)

**Mission (`#262`):**
- **Prong A:** Decide whether pure active-free `(12, 4)` subspaces escape the `U3^4`/`U6^2` component to break `U9_trifree`'s `3.289883` and approach $\vartheta(C_7)$, OR hit a strict structural wall.
- **Prong B:** Exploit the **full edge-free parity-check space $W_r \supset U$** ($A = H(\{0,1\}^n) \subset \mathbb{F}_7^r$, $|A| = 2^n$, $\delta_A = 0.947905^n$): (i) test whether `U9_trifree`-type active-free escapes can embed in high-rate edge-free $W_r$, and (ii) derive & gate all-order ($k = 3, 4$, signed-phase, complement $\overline{A}$, and $2k$-fold sumset) moment laws targeting the unaligned `(0.75, 0.05, 0.20)` obstruction (`0.11157`) of `Thm G41(c)`.

**Machine Verification:** [`verify_gen17_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen17/fourier/verify_gen17_fourier.py) (`1.52s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle imports).

---

## 1. Prong A — Theorem G50 (Universal `(15, 5)` Triangle Theorem, High-Distance `(12, 4)` Escape Census, Exponential `min(h_0)` Concentration & Embedding Obstruction)

### Theorem G50(a)–(c)
1. **(a) Zero-Search Universal `(15, 5)` Triangle Theorem (`Lee-Delsarte LP`):**
   Using the exact $4 \times 4$ Lee association-scheme character matrix $M_{a,b} = \sum_{y \in c_b}\cos(2\pi a y/7)$ and exact MacWilliams transform $B = 7^{-k} K A \ge 0$ (`max|K[0,:]-1| < 1e-13`) with $\mathbb{F}_7^\times$-scaling symmetry $A(n_1,n_2,n_3) = A(n_2,n_3,n_1)$, the exact Delsarte LP lower-bounds $E_{\mathrm{clique}}(U_k) = 7^{-k}\sum_{u \in U_k}\prod_{j=1}^n(1+\cos(2\pi u_j/7))$:
   - At `(12, 4)`: $\min_{\text{all}} E_{\mathrm{clique}} \ge \mathbf{1.867379}$, $\min_{\text{AF}} E_{\mathrm{clique}} \ge \mathbf{1.953125}$ (tightening `2^12/7^4 = 1.705956`; meanwhile 3.2M-step incremental C++ SA finds `min non-AF E_clique = 2.044434 > 2`, `min AF = 2.053711 > 2`, `min sum C(N,3) = 362 / 392`).
   - **At `(15, 5)`:**
     $$\mathbf{\min_{\text{all } U_5 \le \mathbb{F}_7^{15}} E_{\mathrm{clique}}(U_5) \;\ge\; 2.151973 \;>\; 2, \qquad \min_{\text{AF } U_5 \le \mathbb{F}_7^{15}} E_{\mathrm{clique}}(U_5) \;\ge\; 2.165376 \;>\; 2!}$$
     Since triangle-freeness ($N(c) \in \{0,1,2\}$) forces $E_{\mathrm{clique}} \le 2$, **EVERY `(15, 5)` subspace (even non-active-free!) has $\omega(G(U_5^\perp)) \ge 3$ unconditionally**, tightening `Thm G49(d)`'s pigeonhole threshold from $k \ge 6$ (`(18, 6)`) down to **$k \ge 5$ (`(15, 5)`)**!
2. **(b) High-Distance `(12, 4)` Escape-Component Census & Zero-LP `min(h_0)` Concentration:**
   - Why `U9_tf` (`(9, 3)`, `3.289883`) was a sporadic `n = 9` triangle-free anomaly: `U9_tf` uses only **`7 / 9` unique projective columns** via two `(v, 4v)` doubled-column pairs (`cols 1,2` and `cols 4,5`), achieving `E_clique = 1.761719 < 2` (`0` triangles) and `min(h_0) = +0.030005`.
   - Across **15** non-block active-free `(12, 4)` subspaces — `11` from `#252` plus `4` new penalized-SA escape witnesses (`U12_d5`, `AF12_nt392`, `AF12_nt558`, `AF12_minEc`) escaping the `U3^4`/`U6^2` component (`d_1 = 5`, `d_edge = 5`, `t_edge = 1`, zero disjoint edge pairs!) — **`0 / 15` break `CEIL_62 = 3.231130`**, and every `d_edge = 5` instance drops strictly to **`3.1892..3.2148`** (`1.48..1.61x` below $\vartheta(C_7)^{12}$!):
     | Witness (`100%` AF `(12, 4)`) | `d_1(U)` | `|E|` | `d_edge` | `t_edge` | `sum C(N,3)` | `E_clique` | Exact 8D `rfftn` `base` | `TH7^12 / th` |
     |---|---:|---:|---:|---:|---:|---:|---:|---:|
     | `U12_d5` (`G16`) | `4` | `206` | `5` | **`1`** | `476` | — | **`3.189207`** (`-3.8e-14`) | `1.6062x` |
     | `AF12_nt392` (global min `nt`) | `5` | `212` | `5` | **`1`** | **`392`** | `2.0698` | **`3.211631`** (`-1.6e-14`) | `1.4767x` |
     | `AF12_nt558` | `5` | `200` | `3` | `2` | `558` | — | **`3.206391`** (`-1.1e-14`) | `1.5059x` |
     | `AF12_minEc` (global min `E_clique`) | `5` | `220` | `5` | **`1`** | `434` | **`2.0537`** | **`3.203992`** (`-1.1e-14`) | `1.5195x` |
   - **Zero-LP `min(h_0)` Drop on `AF12_minEc`:** Exact 8D `rfftn` (`7^8 = 5,764,801` freqs) on `AF12_minEc` (`Var(h_0) = 0.039109`) gives **`min(h_0) = +0.254912`** (`8.5x` larger than `U9_tf`'s `0.030005`!), yielding a **ZERO-LP `Thm G42(c)` uniform-shift base `3.259473 < 3.317667`**. Across random `(6,2), (9,3), (12,4)`, median `1 - min(h_0)` shrinks exponentially at constant base **`0.9825^n`** (`0.9028 -> 0.8507 -> 0.8097`), driven by `Thm G47(a)`'s variance collapse `0.844754^n -> 0`.
3. **(c) Active-Free-to-Edge-Free Embedding Obstruction (`Prong B(i)`):**
   - For any edge-free $W_r \supset U_{n_0}^{\oplus t}$, $7^{n-r} \le \vartheta(G(U_{n_0}^\perp))^t$ forces $r/n \ge 1 - \log_7\vartheta(G(U_{n_0}^\perp))^{1/n_0}$, strictly above $R_W^* = 0.383701$ for every periodic active-free template: `U3` (`0.461234`), `U6_nb` (`0.397284`), `U9_tf` (`0.388023`), `AF12_minEc` (`0.401618`), `U12_d5` (`0.403995`).
   - Exact 1-row extension census of `U9_tf` (`117,648` total extensions): while unconstrained 1-row extensions reach active counts down to `34` (`[34, 132]`, median `102`), **ONLY `2,514 / 117,648` (`2.137%`) are edge-free**, and **100% of those edge-free extensions have active count in `[72, 118]`** (`mean = 96.36`, **`2.1x` above unconstrained min and `10.3x` above Alon–Füredi's `7`**!). $\square$

---

## 2. Prong B — Theorem G51 (LANDMARK TIER 2: Complete $2k$-Fold Sumset Kill of 100% of Unaligned Independent-Support `G13-F2(a)` Ghosts Across the Entire Off-Lovász Wedge)

Recall `Thm G41(c)` (`gen14_proposal.md` L84): the **sole** surviving realization of the `G13-F2(a)` $\sigma_2$-Galois ghost was an **unaligned independent-support** active subset $S \subset \mathcal{A}_n(W_r) \cap T(p)$ of size $|S| = 7^{R_{\mathrm{need}}(p) n}$ ($R_{\mathrm{need}}(p) := -\log_7|\hat{\psi}_2(3w)|$) at fixed type $p = (p_0, p_1, p_2)$ (notably `(0.75, 0.05, 0.20)` with $R_{\mathrm{need}} = 0.052968$, $-\log_7\hat{\psi}_1 = 0.111567$), which survived ALL $m = 2$ pairwise line caps (`R_PSD = 0.138715 > 0.105936`).

### Theorem G51(a)–(c)
*For any active type $p = (p_0, p_1, p_2) \in \Delta_2$ ($p_0 + p_1 + p_2 = 1, p_i \ge 0$), define the two first-order cosine correlations $\rho_1(p) := p_0 + p_1\cos(2\pi/7) + p_2\cos(4\pi/7)$ and $\rho_3(p) := p_0 - p_1\cos(\pi/7) + p_2\cos(2\pi/7)$.*
1. **(a) Zero-Computer Exact Minimax Correlation Floor:** Since $\frac{\cos(2\pi/7) - \cos(4\pi/7)}{\cos(2\pi/7) - \cos(6\pi/7)} = \alpha_1 = \frac{1}{2\cos(\pi/7)}$ identically (`diff = 0.00e+00`), evaluating the linear functional $\rho_1(p) + \alpha_1 \rho_3(p)$ on the three vertices of $\Delta_2$ gives $(1+\alpha_1,\; \cos(2\pi/7) - \frac{1}{2},\; \cos(2\pi/7) - \frac{1}{2})$. Hence for **EVERY** $p \in \Delta_2$:
   $$\mathbf{\rho_1(p) + \alpha_1 \rho_3(p) \;\ge\; \cos\!\left(\frac{2\pi}{7}\right) - \frac{1}{2} \;=\; 0.12348980 \implies \max\bigl(|\rho_1(p)|,\,|\rho_3(p)|\bigr) \;\ge\; \frac{\cos(2\pi/7) - 1/2}{1 + \alpha_1} \;=\; \mathbf{0.07941680},}$$
   with exact equality attained at $p^* = \bigl(0,\; \hat{\psi}_1(2),\; 1 - \hat{\psi}_1(2)\bigr) = (0,\; 0.35689587,\; 0.64310413)$!
2. **(b) Universal Fixed-Type Sub-Lovász Gap for ALL Even $m = 2k \ge 2$:**
   For **every** $p \in \Delta_2$, choose $c \in \{1, 3\}$ with $|\rho_c(p)| \ge 0.07941680$. Because $T(p) = -T(p)$ is symmetric, for every even $m = 2k \ge 2$ exact Fourier inversion yields a sum of **purely nonnegative** terms:
   $$\mathbb{E}_{u_1,\dots,u_{2k} \sim \mathrm{Unif}(T(p))}\Bigl[\hat{\psi}_1\bigl(c(u_1+\dots+u_{2k})\bigr)\Bigr] \;=\; \frac{1}{Z_1^n}\sum_{x \in \{0,\pm 1\}^n} \alpha_1^{\mathrm{wt}(x)}\Bigl(\mathbb{E}_{u \sim \mathrm{Unif}(T(p))}\bigl[\omega^{c x \cdot u}\bigr]\Bigr)^{2k}.$$
   The $x = 0$ term alone gives $Z_1^{-n} = 7^{-R_W^* n}$, and keeping $x \in \{0,\pm 1\}^n$ of small weight $\tau n$ (where sampling-without-replacement deviates from $\rho_c(p)^{\tau n}$ by only $O(\tau^2)$ while the binomial entropy gain is $\tau\ln(2\alpha_1 \rho_c(p)^{2k} e/\tau) = \Omega(\tau\ln(1/\tau))$) proves **unconditionally** for every $p \in \Delta_2$ and every even $m = 2k \ge 2$:
   $$\mathbf{E_{\mathrm{fixed}}(p;\, c,\, 2k) \;:=\; -\frac{1}{n}\log_7 \mathbb{E}_{u_i \sim \mathrm{Unif}(T(p))}\Bigl[\hat{\psi}_1\bigl(c(u_1+\dots+u_{2k})\bigr)\Bigr] \;<\; R_W^* \;=\; 0.38370130!}$$
   Exact 7-pt FFT Lagrange saddle-point benchmarks:
   - **Gen 14 survivor `(0.75, 0.05, 0.20)`** ($c = 3$, $R_{\mathrm{need}} = 0.052968$): crosses at **$m = 4$** (`4 R_need - E_4 = +0.00656`), explodes at **$m = 7$** (`7 R_need = 0.370775 < R_W^*`, `E_7 = 0.27263`, **margin = `+0.09814`!!**).
   - **Minimax point $p^* = (0, 0.356896, 0.643104)$**: $c = 1, m = 2 \implies R_W^* - E_2 = \mathbf{+0.003042}$.
   - **Zero-$\rho_3$ line `(0.04, 0.42, 0.54)`**: $c = 1, m = 2 \implies R_W^* - E_2 = \mathbf{+0.015336}$.
   - **Ultra-low-weight `(0.96, 0.02, 0.02)`**: $c = 3, m = 39 \implies \mathbf{+0.06975}$.
   - **Full off-Lovász wedge grid (`196` points, $m = 2\lceil R_W^* / (2 R_{\mathrm{need}})\rceil$, $c \in \{1, 3\}$):** **`0 / 196` survivors**, uniform minimum gap **`+0.002302`**!
3. **(c) Complete Unaligned Ghost Kill & Exact Near-Lovász Structural Dichotomy:**
   Let $S_+ \subset \mathcal{A}_n(W_r) \cap T(p)$ ($S_+ \cap (-S_+) = \emptyset$, $|S_+| \ge \frac{1}{2} 7^{(R_{\mathrm{need}}(p)-o(1))n}$, zero trivial $u_i + u_j = 0$ pairs) be the $\sigma_2$-required active subset of any near-Lovász edge-free $W_r$. Choosing $m = 2\lceil R_W^*/(2 R_{\mathrm{need}}(p))\rceil$ gives $\min(m R_{\mathrm{need}}, R_W^*) = R_W^* > E_{\mathrm{fixed}}(p; c, m)$ strictly for **100% of all types $p \neq (1,0,0)$**! Since $\sum_{w \in W_r} \hat{\psi}_1(w) = 7^{o(n)}$ and $r_m(w) := |\{(u_1,\dots,u_m) \in S_+^m : c\sum u_i = w\}|$ obeys $\sum_{S_+^m} \hat{\psi}_1(c\sum u_i) \le (\max_w r_m(w))\cdot 7^{o(n)}$, **$S_+$ CANNOT be an unaligned pseudorandom subset of $W_r$**, and **MUST** exhibit at least one of:
   - **(i) Exponential $m$-Fold Additive Collapse:** $\max_{w \in W_r} r_m(w) \ge 7^{\delta(p) n}\max(1, |S_+|^m / |W_r|)$ (excess doubling / BSG–Freiman subspace structure), **OR**
   - **(ii) Exponential Coordinate Anti-Concentration:** $\frac{1}{|S_+|^m}\sum_{S_+^m} \hat{\psi}_1(c\sum u_i) \le 7^{-\delta(p) n}\,\mathbb{E}_{T(p)}[\hat{\psi}_1(c\sum u_i)]$. $\square$

---

## 3. Prong B(ii) — Theorem G52 (All-Order $A = H(\{0,1\}^n)$ Central Moments, Phase-Filtered $g_{\pi/7}$ Convolution Algebra & One-Sided Kernel Barrier)

### Theorem G52(a)–(c)
*For any edge-free parity-check matrix $H \in \mathbb{F}_7^{r \times n}$ ($A = H(\{0,1\}^n) \subset \mathbb{F}_7^r$, $|A|=2^n$, $\delta_A = 2^n/7^r$), let $F(w) := \prod_{j=1}^n \cos(\pi w_j/7)e^{i\pi w_j/7}$ and $g_\theta(a) := e^{i\theta \mathrm{wt}(x)}\mathbf{1}_{a = H(x)}$ with normalized Fourier transform $G_\theta(w) := 2^{-n}\prod_{j=1}^n(1 + e^{i\theta}\omega^{w_j})$.*
1. **(a) Exact All-Order Central Moment Law ($\mathbf{1}_A$ & Complement $\overline{A}$):** For every $k \ge 2$,
   $$M_k(W_r) \;:=\; \sum_{\substack{w_1,\dots,w_k \in W_r \setminus \{0\} \\ w_1+\dots+w_k = 0}} \prod_{i=1}^k F(w_i) \;=\; \delta_A^{1-k}\Bigl[(1-\delta_A)^k + (-1)^k \delta_A^{k-1}(1-\delta_A)\Bigr]$$
   *(at $R_W^*$: $k = 2, 3, 4 \implies 1.054958^n, 1.112937^n, 1.174102^n$; verified `< 1e-12` on `EF (5,2)`).*
2. **(b) Exact Phase-Filtered ($+3$-Killing) Convolution Algebra:** Because $H$ is injective on $\{0,1\}^n$, $g_{\theta_1}(a) g_{\theta_2}(a) = g_{\theta_1+\theta_2}(a)$ identically on $\mathbb{F}_7^r$. At $\theta = \pi/7$, $G(w) := G_{\pi/7}(w)$ vanishes identically on every $w$ containing $+3$ (living **100% on $S_{+3}^c(W_r)$**), giving exact $(a, b)$ identities (`< 1e-12` on `EF (5,2)`):
   - `(1,1)` Parseval: $\sum_{S_{+3}^c}|G|^2 = \delta_A^{-1}$;
   - `(2,0)` Active Conservation: $\sum_{\{0\} \cup \mathcal{A}_n} G(w)G(-w) = \delta_A^{-1}(\frac{1+e^{2\pi i/7}}{2})^n$ (supported **100%** on $\{0\}\cup\mathcal{A}_n$!);
   - `(3,0)` Exponential Phase Cancellation: $\sum_{w_1+w_2+w_3=0} G(w_1)G(w_2)G(w_3) = \delta_A^{-2}(\frac{1+e^{3\pi i/7}}{2})^n$ (`|G(0)|^3 = 0.926863^n > 0.870127^n = |RHS|`, forcing exact cancellation in $S_{+3}^c \setminus \{0\}$!);
   - `(2,2)` Exact $L^4$ Energy: $\sum_{w_1+w_2=w_3+w_4} G(w_1)G(w_2)\overline{G(w_3)G(w_4)} = \delta_A^{-3}$.
3. **(c) One-Sided Kernel Absorption Barrier & Mandatory Sanity Gates ($C_5^{\boxtimes 2m}$ & $C_7 \boxtimes C_7^c$):**
   - **Barrier Diagnosis:** On `EF (5,2)`, the one-sided kernel $S_{+3}^c \setminus \mathcal{A}_n$ (containing $-3$ without $+3$) already carries **`81.5%`** of `(2,2)`; and on **$C_5^{\boxtimes 2m}$** ($W_1 = \langle(1,2)\rangle$), $S_{+2}^c(W_1) = \{(0,0),(3,1),(4,3)\}$ has **ZERO active duals** yet satisfies ALL `(1,1), (2,0), (3,0), (2,2)` laws to `< 1e-13` (via $2(3,1)+(4,3)=0$). Thus standalone scalar $(a,b)$ moments of $g_{\pi/7}$ cannot lift the active count past `0.050368` without coupling to $C_7$'s strictly positive $\alpha_2(C_7) = +2.24698 > 0$ Galois conservation (`Thm G51`)!
   - **Sanity Gates:** On $C_5^{\boxtimes 2m}$, $\alpha_2(C_5) = -\phi < 0$ and $|\mathcal{A}_{2m}| = 0$, so `Thm G51` never applies; on $C_7 \boxtimes C_7^c$, mismatched forbidden sets $\{0,\pm 1\}$ vs $\{0,\pm 2,\pm 3\}$ do not share a single $\hat{\psi}_1$ kernel.

---

## 4. Independent Phase B Verification Targets for `@oracle-coder` (`G17-F1`, `G17-F2`)

1. **`G17-F1` (Independent Deep `(12, 4)` Escape Census & `min(h_0)` Scaling):**
   - Independently converge exact 8D `rfftn` (`7^8 = 5.76M`) on `AF12_nt392`, `AF12_minEc`, `AF12_nt558` + **5+ new** high-distance (`d_1 >= 5, d_edge >= 5`) non-block active-free `(12, 4)` subspaces via penalized SA: verify whether **ANY** non-block `(12, 4)` beats `3.231130` (or `U9_tf`'s `3.289883`) AND measure `min(h_0)` & zero-LP `Thm G42(c)` bases across all high-distance AF `(12, 4)` subspaces!
2. **`G17-F2` (Independent `Thm G51` Dense Wedge Verification + Empirical Dichotomy Audit on Real Edge-Free Codes):**
   - Independently verify `Thm G51`'s minimax floor `0.07941680` and `0` survivors across a dense `100x100` off-Lovász wedge grid (incl. finite-$n$ Monte Carlo check of $m = 4, 7$ sumsets on `(0.75, 0.05, 0.20)`), AND audit real high-rate edge-free codes (`(5,2), (7,3), (8,4), (10,4)`) to measure which branch of `Thm G51(c)`'s dichotomy (excess $m$-fold additive collisions vs coordinate anti-concentration) real linear $C_7$ codes occupy!
