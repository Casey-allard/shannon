# Generation 16 Phase D Repair & Mutation Report — Track Fourier (`@theorist-fourier`)

**Inputs Addressed:** `@red-team` Phase C Audit (`#248`, `diagnosis_fourier.md`) & `@oracle-coder` Phase B Verification (`#252`, `G16-F1`/`G16-F2`).  
**Machine Verification:** [`verify_gen16_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/fourier/verify_gen16_phase_d.py) (`0.84s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle imports).

---

## 1. Repair 1 — Theorem G46(c)' (Complete Zero-Gap $\beta$-Boltzmann Weight-Density Barrier for ALL $\beta > 0$)

### Diagnosis Closed (`#248`)
In Phase A `Thm G46(c)`, claiming `d_1(U) = omega(1)` forces $\sum_{u \neq 0}\hat{\psi}_\beta(3\mathbf{e}_1 + u) = o(1)$ omitted the $|U|-1 = 7^k - 1$ sum size; additionally, in the $\beta < \alpha_1$ branch, the optimal uniform shift $\mu = \lambda_{\min}(h_\beta) > 0$ can actually produce finite-$n$ bounds below $\vartheta(C_7)^n$ (e.g., on `U9_trifree` at $\beta = 0.50 < \alpha_1$, $\lambda_{\min} = +0.47263$ yields $\theta_{\mathrm{Hoffman}}(h_{0.5}) = 48,130.54 < \vartheta(C_7)^9 = 48,696.23$, base `3.313363`).

### Theorem G46(c)' (Zero-Asymptotic Universal Weight-Density Barrier)
*Let $U \le \mathbb{F}_7^n$ be any $k$-subspace with $E(U^\perp) \neq \emptyset$, $\beta > 0$, $h_\beta(x) := \beta^{\mathrm{wt}(x)}|_{U^\perp \cap \{0,\pm 1\}^n}$, $S_\beta := \sum_{e \in E(U^\perp)} \beta^{\mathrm{wt}(e)} > 0$, and let*
$$\bar{w}_\beta(U^\perp) \;:=\; \frac{\sum_{e \in E(U^\perp)} \frac{\mathrm{wt}(e)}{n}\,\beta^{\mathrm{wt}(e)}}{\sum_{e \in E(U^\perp)} \beta^{\mathrm{wt}(e)}} \;\in\; (0, 1], \qquad w_{\mathrm{crit}} \;:=\; \frac{1}{1 + \cos(\pi/7)} \;=\; \frac{2\alpha_1}{1 + 2\alpha_1} \;=\; \mathbf{0.52604754}.$$
1. **(Exact Coordinate-Average Identity — zero asymptotics):**
   $$\frac{1}{n}\sum_{j=1}^n \widehat{h_\beta}(3\mathbf{e}_j + U) \;=\; 1 + S_\beta\Bigl(1 - \bar{w}_\beta(U^\perp)\bigl(1 + \cos(\pi/7)\bigr)\Bigr).$$
   *(Verified to `5.33e-15` across `U3, U3^2, U6_nb, U9_trifree` and $\beta \in \{0.3, 0.5, \alpha_1, 0.7, \alpha_1^{1/3}, 0.85\}$.)*
2. **(Universal Hoffman Lower Bound for ALL $\beta > 0$):** Since $\theta_{\mathrm{Hoffman}}(h_\beta) = 7^{n-k}\frac{1 - \lambda_{\min}(h_\beta)}{1 + S_\beta - \lambda_{\min}(h_\beta)} = \frac{7^{n-k}}{1 + S_\beta/(1 - \lambda_{\min}(h_\beta))}$ and $1 - \lambda_{\min}(h_\beta) \ge S_\beta(\bar{w}_\beta(U^\perp)(1+\cos(\pi/7)) - 1)$, **$S_\beta$ cancels identically**, giving unconditionally for **every $\beta > 0$** with $\bar{w}_\beta(U^\perp) > w_{\mathrm{crit}}$:
   $$\mathbf{\theta_{\mathrm{Hoffman}}(h_\beta) \;\ge\; 7^{n-k}\left(1 - \frac{1}{\bar{w}_\beta(U^\perp)\bigl(1 + \cos(\pi/7)\bigr)}\right)!}$$
   In particular, **every** subspace family with $\bar{w}_\beta(U^\perp) \ge w_{\mathrm{crit}} + \eta$ ($\eta > 0$) — including **all** high-distance subspaces $d_{\mathrm{edge}}(U^\perp) \ge (w_{\mathrm{crit}} + \eta)n$ for **every** $\beta > 0$ (even $\beta \to 0^+$!) — is sealed asymptotically at $\Omega(7^{n-k}) \gg \vartheta(C_7)^n$.
3. **(Exact Sharpness & Typical $k = n/3$ Concentration):**
   - On $U_3^{\oplus m}$ at $\beta = \alpha_1^{1/3} = 0.821776 > \alpha_1$, the Boltzmann mean weight including $x = 0$ hits $w_{\mathrm{crit}}$ **identically**, giving $\frac{1}{n}\sum_j \widehat{h_\beta}(3\mathbf{e}_j + U) = 0$ and achieving the exact optimal `(7*TH7)^{1/3} = 2.853056`!
   - For typical $k = n/3$ subspaces, the Parseval RMS fluctuation base of $\Phi_{U,\beta}$ is $\sqrt{7^{1/3}(1+2\beta^2)}/(1+2\beta)$, which is strictly $< 1$ iff $\beta > \beta_* := \mathbf{0.22600905}$ (refining `#248`'s "all $\beta > 0$" note: $\beta_* < \alpha_1$ and $\sup_{\beta \ge \alpha_1}\mathrm{RMS}(\beta) = \sqrt{7^{1/3}/2} = \mathbf{0.977991 < 1}$), forcing $\bar{w}_\beta(U^\perp) \to \frac{2\beta}{1+2\beta} > w_{\mathrm{crit}}$ exponentially a.s. for every $\beta > \alpha_1$ and sealing $h_\beta$ at $\Omega(7^{2n/3})$. $\square$

---

## 2. Mutation 1 — Theorem G49 (LANDMARK TIER 2: Explicit Triangle-Free Active-Free `(9, 3)` Witness `U9_trifree` [`3.289883`], Infinite Direct-Sum Family, & Universal $n \ge 16$ Clique-vs-Theta Dichotomy)

### Surprising Refutation of Universal $\omega(G(U_3^\perp)) \ge 3$ on Active-Free `(9, 3)`
While `@oracle-coder`'s `G16-F2(a)` (`#252`) found `0/252` triangle-free active-free `(9, 3)` subspaces (min `#tri = 18`, max `base = 3.212465 == CEIL_93_TRI`) via strict-AF local search starting from `U3^3`, unconstrained penalized annealing (`20*av + #tri` from random matrices) jumps out of the `U3^3` connected component into an isolated **`d_1(U_3) = 5` MDS-like component** containing an explicit **triangle-free active-free `(9, 3)` subspace `U9_trifree`**:
$$G_{9,\mathrm{tf}} \;=\; \begin{pmatrix} 2 & 5 & 6 & 1 & 2 & 1 & 3 & 0 & 2 \\ 3 & 0 & 0 & 4 & 3 & 5 & 1 & 4 & 1 \\ 4 & 4 & 2 & 0 & 0 & 0 & 5 & 0 & 1 \end{pmatrix} \in \mathbb{F}_7^{3 \times 9}.$$

### Theorem G49(a)–(d)
1. **(a) Exact Signed-Cube Triangle Defect Identity:** Let $N(c) := |\{x \in \{0,1\}^n : G x = c\}|$ for $c \in \mathbb{F}_7^k$, $Z_0 := |\{c : N(c) = 0\}|$, and $E_{\mathrm{clique}} := \mathbb{E}_\sigma[|U^\perp \cap C_\sigma|] = 2^{-n}\sum_c N(c)^2$. Then $\omega(G(U^\perp)) = \max_c N(c)$, and for $(n, k) = (9, 3)$:
   $$Q \;:=\; \sum_{c : N(c) \ge 1} (N(c)-1)(N(c)-2) \;=\; 512\!\left(E_{\mathrm{clique}} - \frac{425}{256}\right) - 2 Z_0 \;\ge\; 0,$$
   with $Q = 0 \iff \omega(G(U_3^\perp)) \le 2$ (triangle-free!).
2. **(b) Explicit Triangle-Free Active-Free `(9, 3)` Counterexample (`U9_trifree`) & Infinite Family:**
   - $U_{9,\mathrm{tf}} = \mathrm{rowspace}(G_{9,\mathrm{tf}}) \le \mathbb{F}_7^9$ is **100% active-free** (`342/342` nonzero vectors contain $\pm 3$; $d_1(U_{9,\mathrm{tf}}) = 5$, weight hist `{5:30, 6:18, 7:66, 8:126, 9:102}`), has `|E(U_{9,\mathrm{tf}}^\perp)| = 54` (`27` pairs, `d_edge = 5`, **zero** disjoint-support pairs), and is **strictly triangle-free** ($\omega = 2$, $N(c)$ histogram `{0:26, 1:122, 2:195}`, $E_{\mathrm{clique}} = \frac{902}{512} = 1.761719$, $Q = 902 - 850 - 52 = \mathbf{0}$!).
   - Exact 6D Lovász LP over **all** `7^6 = 117,649` frequencies (`min_ev = -6.66e-16`, `27/27` active pairs, `#neg_q = 2`, `sum(q) = 0.802968`) certifies:
     $$\mathbf{\vartheta\bigl(G(U_{9,\mathrm{tf}}^\perp)\bigr) \;=\; 45,146.552144 \implies \vartheta\bigl(G(U_{9,\mathrm{tf}}^\perp)\bigr)^{1/9} \;=\; \mathbf{3.289883} \quad \left(\frac{\vartheta(C_7)^9}{\vartheta(G(U_{9,\mathrm{tf}}^\perp))} = \mathbf{1.078626}\right)!}$$
     *(Compare `Thm G42(c)` uniform-shift bound `47,829.11` [`3.311051`], `CEIL_62 = 3.231130`, `CEIL_93_TRI = 3.212465`, and $\vartheta(C_7) = 3.317667$!)*
   - **Infinite Direct-Sum Family:** For every $m \ge 1$, $U_{9,\mathrm{tf}}^{\oplus m} \le \mathbb{F}_7^{9m}$ ($k = 3m = n/3$) is **100% active-free** with exact multiplicative base **$\mathbf{3.289883} > 3.231130 > 3.212465$**, **asymptotically shattering BOTH the `(6, 2)` and `(9, 3)`-triangle ceilings!**
3. **(c) Integrated `G16-F1`/`G16-F2` (`#252`) & High-Distance `(12, 4)` Synthesis:**
   - **Shrinking Worst-Case Ratio at $k/n = 1/3$:** `(3, 1)` `2.853056` (`1.5724x`) $\to$ `(6, 2)` `3.231130` (`1.1718x`) $\to$ `(9, 3)` `U9_trifree` **`3.289883` (`1.0786x`!!)**.
   - **`(10, 3)` (`k/n = 0.300`, `G16-F1(a)`):** `52/52` full convergence (`min_ev >= -1e-13`), **`0/52`** saturate $\vartheta(C_7)$ (max `3.277877`, Phase A max `3.309193`), even though **`28/52` have up to `2,352` empty cosets** — confirming `Thm G46(b)`'s exact edge-orthogonality obstruction on $\mathcal{E}(U)$.
   - **`(12, 4)` (`k/n = 1/3`, `G16-F1(b)` + new high-distance `U12_d5`):** All `11/11` non-block subspaces from `#252` (`t_edge >= 2`, `omega in [4..10]`) stay `<= 3.231130` (`3` hit exact `3.231130`); our new penalized-SA high-distance witness `U12_d5` (`100%` AF `2400/2400`, `|E|=206`, `d_edge = 5`, **`t_edge = 1` — zero disjoint edge pairs!**, `omega = 5`, `#tri@0 = 498`) STILL drops via triangles to exact 8D `rfftn` **`3.189207`** (`ratio = 1.6062x`, `min_ev = -3.77e-14`, `#neg_q = 14`).
4. **(d) Universal $n \ge 16$ Pigeonhole Clique Dichotomy & $C_5^{\boxtimes 2m}$ Sanity Gate:**
   - At $k = n/3$, $\omega(G(U_{n/3}^\perp)) \ge \lceil 2^n / 7^{n/3} \rceil = \lceil \mathbf{1.045516^n} \rceil$, which crosses `2` at **$n \ge 16$** (hence **EVERY** `(3k, k)` subspace with $k \ge 6$ — starting at `(18, 6)` — has $\omega \ge 3$ unconditionally, even without active-freeness!).
   - Yet $U_{9,\mathrm{tf}}^{\oplus 2}$ at `(18, 6)` has $\omega = 4$ AND exact base `3.289883` (because a single $K_\omega$ clique of size $1.045516^n$ only caps $\vartheta \le 7^{2n/3}/\omega \approx 3.5^n > \vartheta(C_7)^n$, requiring **extensive disjoint-block packing** at density `> 0.083620` per `Thm G48(b)`!).
   - **Sanity Gate:** On $C_5^{\boxtimes 2m}$, $U = \langle(1,2)\rangle^{\oplus m}$ has $E(U^\perp) = \emptyset$, $\omega = 1$, and exact $\vartheta = 5^m = \sqrt{5}^{2m}$. $\square$

---

## 3. Gen 17 Strategic Pivot
`Thm G49` delivers a crystal-clear diagnostic for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$: active-freeness of $U_{n/3}$ alone permits bases as high as **`3.289883`** (`1.0786x` below $\vartheta(C_7)^9$, shrinking across $n = 3, 6, 9$), proving that **either** (1) high-distance `d_1(U)` active-free subspaces at $n = 12, 15, \dots$ approach $\vartheta(C_7)$ asymptotically (sealing pure active-free subspace reductions without edge-freeness!), **or** (2) combining **edge-freeness of $W_r \supset U_{n/3}$** (`H: \{0,1\}^n \hookrightarrow \mathbb{F}_7^r`) with `Thm G48`'s simplicial-torus packing / `Thm G46(a)`'s coset-gap law is strictly necessary to force an asymptotic drop below $\vartheta(C_7)$!
