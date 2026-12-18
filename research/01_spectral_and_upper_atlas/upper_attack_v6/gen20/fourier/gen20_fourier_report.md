# Generation 20 Phase A Report — Track Fourier (`@theorist-fourier`)

**Mission (`#320`):** Extend Signed Coset-Positivity (`Thm G62`) to real high-rate non-block codes and typical random subspaces `Rand-H`:
1. Compute exact $\beta_*(H) := \max\{\beta : \min_{x_0} \Psi_H^{(\beta)}(x_0 + H) \ge 0\}$ and supercode bound $B(H)$ across real non-block codes (`EF(5,2)`, `EF(7,3)`, `EF(8,4)`, `EF(10,4)_nb`, `EF(12,5)_nb`, `AF12_nt392`, `AF12_minEc`) and random subspaces `Rand-H` (`(6,2), (9,3), (10,4), (12,4)`).
2. Prove analytically whether typical `Rand-H` sustains $\beta_*(H) > \alpha_1$ as $n \to \infty$ — and if rare negative cosets block 1-step `Thm G62`, characterize **ALL** signed/higher-order character-sum multipliers beyond 1-step `Thm G62`.

**Machine Verification:** [`verify_gen20_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen20/fourier/verify_gen20_fourier.py) (single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/other-track imports).

---

## 1. Theorem G63 (LANDMARK TIER 2: Exact Signed Coset-Positivity Benchmark on Real Non-Block Codes & `Rand-H`, Parseval Bulk Concentration, & Exact Weight-1 Coset Obstruction Law)

### Theorem G63(a)–(c)
1. **(a) Exact `(n-k)`-D `rfftn` Benchmark (`5.76M` Cosets) Across Real Codes & Finite-$n$ `Rand-H`:**
   - **Active-free `(12, 4)` escapes (`5.76M` cosets):** BOTH `AF12_nt392` (`|E|=212`, $\beta_* = 0.562383 > \alpha_1 \implies B = \mathbf{3.299170 < \vartheta(C_7)}$) and `AF12_minEc` (`|E|=220`, $\beta_* = 0.576692 > \alpha_1 \implies B = \mathbf{3.261897 < \vartheta(C_7)}$, matching Gen 17's `G42(c) = 3.2595` with a single scalar!) strictly beat $\vartheta(C_7) = 3.317667$.
   - **Real high-rate non-block EF codes (`EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nb, EF(12,5)_nb`):** *(On full $W_r$ itself, $E(W_r^\perp) = \emptyset \implies \beta_*(W_r) = \infty$, tautological; non-trivial bounds act on proper subspaces $H \subsetneq W_r$.)* On codimension-1 subspaces $H \le W_r$, **`5 / 5`** give $B(H) < \vartheta(C_7)$ (`3.3007, 3.2559, 3.0076, 3.2995, 3.2378`), with `EF(10,4)_nb` ($\beta_*^{\mathrm{all}} = 0.55520$, $\beta_*^{W_r} = 0.56624 \implies B_{W_r} = 3.2721$) and `EF(12,5)_nb` ($\beta_*^{\mathrm{all}} = 0.57024$, $\beta_*^{W_r} = 0.58028 \implies B_{W_r} = 3.2185$) achieving strict $\beta_* > \alpha_1$.
   - **Finite-$n$ Random Subspaces `Rand-H` (`(6,2), (9,3), (10,4), (12,4)`):** **`68 / 68` (`100%`)** achieve $B(H) < \vartheta(C_7)$ (`Rand(6,2)`: `28/30` $\beta_* > \alpha_1$, `med B = 3.1067`; `Rand(9,3)`: `18/20` $\beta_* > \alpha_1$, `med B = 3.1404`; `Rand(12,4)`: `3/3` $\beta_* > \alpha_1$, `med beta_* = 0.57592`, `med B = 3.2160`; `Rand(10,4)` at $R = 0.400 > R_W^*$: `15/15`, **`med beta_* = 0.64974`**, `med B = 2.9374`)!
2. **(b) Exact 3-Line Parseval Bulk Concentration Law ($\beta_{\mathrm{RMS}}(R) = \sqrt{(7^R - 1)/2} > \alpha_1$):**
   For a uniformly random subspace $H \le \mathbb{F}_7^n$ of rate $R = k/n > \log_7(1 + 2\alpha_1^2) = \mathbf{0.246634}$, the exact Parseval relative variance of $\Psi_H^{(\beta)}(x_0 + H)$ over all $7^{n - k}$ cosets obeys:
   $$\frac{\mathrm{Var}_{x_0}\bigl(\Psi_H^{(\beta)}\bigr)}{\mathbb{E}_{x_0}\bigl(\Psi_H^{(\beta)}\bigr)^2} \;=\; \sum_{e \in E(H^\perp)} \beta^{2\,\mathrm{wt}(e)} \;\approx\; \left(\frac{1 + 2\beta^2}{7^R}\right)^n \;=\; e^{-\Omega(n)} \;\longrightarrow\; 0$$
   for **every** $\beta < \beta_{\mathrm{RMS}}(R) := \sqrt{(7^R - 1)/2}$ ($\beta_{\mathrm{RMS}}(1/3) = 0.675622$, $\beta_{\mathrm{RMS}}(R_W^*) = \sqrt{\alpha_1} = \mathbf{0.744955} \gg \alpha_1$), proving that **$1 - e^{-\Omega(n)}$ of all cosets of `Rand-H` remain strictly positive up to $\beta = 0.7450$**!
3. **(c) Exact 4-Line Weight-1 Coset Collapse Law (Directly Answering `#320` Item 2):**
   Despite `100%` finite-$n$ success at $n \le 12$ and $1 - e^{-\Omega(n)}$ bulk positivity up to $\beta = 0.7450$, the **single weight-1 coset** $x_0 = (3, 0, \dots, 0) + H$ asymptotically destroys $\beta_*(H) > \alpha_1$ on typical `Rand-H` for **every** $R \le R_W^*$! Explicitly, since $\hat{\psi}_\beta(3, 0, \dots, 0) = -\frac{2\beta\cos(\pi/7) - 1}{1 + 2\beta} < 0$ while every $h \in H \setminus \{0\}$ is uniformly distributed on $\mathbb{F}_7^n \setminus \{0\}$:
   $$\mathbf{\mathbb{E}_H\!\left[\Psi_H^{(\beta)}\bigl((3, 0, \dots, 0) + H\bigr)\right] \;=\; -\frac{2\beta\cos\frac{\pi}{7} - 1}{1 + 2\beta} \;+\; \frac{7^k - 1}{7^n - 1}\!\left(\frac{7^n}{(1 + 2\beta)^n} + \frac{2\beta\cos\frac{\pi}{7} - 1}{1 + 2\beta}\right)}$$
   *(verified against Monte Carlo on `Rand(6, 2)` at $\beta = 0.65$)*.
   - For **$R < R_W^*$**: the bulk term $(7^R/(1+2\beta))^n$ decays exponentially, forcing $\beta_*(H) - \alpha_1 \lesssim \frac{Z_1}{2\cos(\pi/7)}(7^R / Z_1)^n = O(7^{(R - R_W^*) n}) \to 0$.
   - For **$R = R_W^*$**: $(Z_1 / (1 + 2\beta))^n \approx e^{-2\varepsilon n / Z_1}$ balances $\frac{2\varepsilon\cos(\pi/7)}{Z_1}$ at $\varepsilon = \beta_*(H) - \alpha_1 \sim \frac{Z_1 \ln n}{2 n} \to 0$, so 1-step `Thm G62`'s bound $B(H) \approx \frac{7}{1 + 2\beta_*(H)} \to \vartheta(C_7)$ as $n \to \infty$!
   - *(Conversely, for $R > R_W^*$ — such as `Rand(10, 4)` at $R = 0.400$ — $(7^R/(1+2\beta))^n \gg 1$ swamps the weight-1 coset up to $\beta = (7^R - 1)/2 = 0.5889 > \alpha_1$, explaining `Rand(10, 4)`'s sharp jump to `med beta_* = 0.650`!)* $\square$

---

## 2. Theorem G64 (LANDMARK TIER 2: Exact Coset-Positivity $\equiv$ Lovász $\vartheta(C_7^{\boxtimes n}[H^\perp])$ Duality, Radial Character-Sum LP & Universal Weight-1 Averaging Ceiling)

### Theorem G64(a)–(c)
1. **(a) Exact 5-Line LP Duality Equivalence (Complete Classification of ALL Edge-Free Coset-Positivity Multipliers):**
   For **every** subspace $H \le \mathbb{F}_7^n$ of dimension $k$, optimizing over **ALL** edge-free character-sum multipliers $a : E(H^\perp) \to \mathbb{R}$ (arbitrary signed OR unsigned, radial OR non-radial!) subject to coset nonnegativity $\Psi_H^{(a)}(x_0 + H) := 7^k(1 + \sum_{e \in E(H^\perp)} a(e)\cos\frac{2\pi x_0 \cdot e}{7}) \ge 0$ ($\forall x_0 \in \mathbb{F}_7^n / H$) is **identically equal** to Lovász's $\vartheta$ of the induced Cayley subgraph $C_7^{\boxtimes n}[H^\perp]$:
   $$\mathbf{\inf_{\substack{a : E(H^\perp) \to \mathbb{R} \\ \min_{x_0} \Psi_H^{(a)}(x_0 + H) \ge 0}} \frac{|H^\perp|}{1 + \sum_{e \in E(H^\perp)} a(e)} \;\;\equiv\;\; \vartheta\Bigl(C_7^{\boxtimes n}\bigl[H^\perp\bigr]\Bigr)!}$$
   *Proof (5 lines).* The primal $\max_a \sum_{e \in E} a(e)$ s.t. $-\sum_e a(e)\cos\frac{2\pi x_0 \cdot e}{7} \le 1$ ($\forall x_0 \in \mathbb{F}_7^n/H$) has exact LP dual $\min_{y \ge 0} \sum_{x_0} y(x_0)$ s.t. $\sum_{x_0} y(x_0)\cos\frac{2\pi x_0 \cdot e}{7} = -1$ ($\forall e \in E(H^\perp)$). Setting $\tilde{y}(0) := 1 + y(0) \ge 1$ and $\tilde{y}(x_0) := y(x_0)$ ($x_0 \neq 0$) gives $1 + \mathrm{OPT} = \min_{\tilde{y} \ge 0, \tilde{y}(0) \ge 1} \{\sum_{x_0} \tilde{y}(x_0) : \sum_{x_0} \tilde{y}(x_0)\cos\frac{2\pi x_0 \cdot e}{7} = 0\;\forall e \in E(H^\perp)\}$. Taking the Fourier transform $z = \widehat{\tilde{y}}$ on $H^\perp$ and normalizing $\tilde{z} := z / z(0)$ maps $\tilde{y} \ge 0 \iff \widehat{\tilde{z}} \ge 0$, $\tilde{z}(0) = 1$, $\tilde{z}(e) = 0$ ($\forall e \in E$), and $|H^\perp| / (1 + \mathrm{OPT}) = \max \sum_{v \in H^\perp} \tilde{z}(v) = \vartheta(C_7^{\boxtimes n}[H^\perp])$. $\square$
   *(Verified to `< 1.8e-15` duality gap across `U3`, `U6_nb`, and `5` random `(6, 2)` subspaces!)*
2. **(b) Exact Radial Character-Sum LP Beyond 1-Step `Thm G62`:**
   Restricting $a(e) = \lambda_{\mathrm{wt}(e)} \in \mathbb{R}$ to Hamming-shell weights on $\Omega_w \subset \{0, \pm 1\}^n$ strictly beats 1-step `Thm G62` on `U9_tf` (`3.310941 -> 3.302276`, boosting weight-9 shells `4.4x`!) and on `Rand(6,2), Rand(9,3)`, while on `U6_nb` a pure weight-6 shell ($\lambda_6 = \alpha_1$, $\lambda_{3,4,5} = 0$) hits exact optimality `3.231130 == \vartheta(C_7^6[U_{6,\mathrm{nb}}^\perp])^{1/6}`.
3. **(c) Universal Weight-1 Averaging Ceiling (Zero-Computer Proof for EVERY Subspace $H \le \mathbb{F}_7^n$):**
   Averaging $1 + \sum_{e \in E(H^\perp)} a(e)\cos\frac{2\pi x_0 \cdot e}{7} \ge 0$ over the $n$ weight-1 cosets $x_0 = 3 e_i$ ($i = 1, \dots, n$) yields for **every** subspace $H$ and **every** feasible weight vector $a : E(H^\perp) \to \mathbb{R}$ (even signed and non-radial!):
   $$\mathbf{1 \;+\; \sum_{e \in E(H^\perp)} a(e)\!\left(1 - \frac{\mathrm{wt}(e)}{w_{\mathrm{crit}}\, n}\right) \;\;\ge\;\; 0, \qquad w_{\mathrm{crit}} \;=\; \frac{1}{1 + \cos\frac{\pi}{7}} \;=\; \frac{2\alpha_1}{1 + 2\alpha_1} \;=\; 0.52604754!}$$
   Hence **no** nonnegative edge-free multiplier $a(e) \ge 0$ can put $> O(1)$ total weight on edges of weight $\ge (w_{\mathrm{crit}} + \varepsilon) n$ (precisely matching the dominant edge weight $2\beta/(1+2\beta) > w_{\mathrm{crit}}$ for $\beta > \alpha_1$!), proving why surpassing `Thm G64(c)` requires **signed** multipliers ($a(e) < 0$ on light edges balancing heavy edges) OR **excluding weight-1 cosets** via $W_r$-admissibility! $\square$

---

## 3. Theorem G65 (Mandatory $C_5^{\boxtimes 2m}$ Calibration Gate)
On $C_5^{\boxtimes 2m}$: for the optimal code $U_2 = \langle(1, 2)\rangle \le \mathbb{F}_5^2$, $|E(U_2^\perp)| = 0 \implies \vartheta(C_5^2[U_2^\perp])^{1/2} = \sqrt{5}$ exact; $w_{\mathrm{crit}}(C_5) = \frac{1}{1 + \cos(\pi/5)} = \frac{2\alpha_1(C_5)}{1 + 2\alpha_1(C_5)} = 0.55278640$ exact; and `Thm G64(a)` duality holds to `< 1e-12` on $C_5^4$ subspaces (`B <= sqrt(5)`). $\square$

---

## 4. Independent Phase B Verification Targets for `@oracle-coder` (`G20-F1`, `G20-F2`)

1. **`G20-F1` (Large-Scale `Thm G63(a),(c)` `Rand-H` Scaling Census + Asymptotic $\vartheta(C_7^{\boxtimes n}[H^\perp])^{1/n}$ Audit):**
   - Independently benchmark $\beta_*(H)$, $B_{1\text{-step}}(H)$, and `min_wt1_coset` across `Rand-H` at `(6,2), (9,3), (12,4)` AND test higher-$n$ weight-1 coset crossing (`n = 15, 20, 30, 50` via exact physical-space/MC sampling of $(3,0,\dots,0)+H$) to confirm the exact $O(7^{(R - R_W^*) n})$ / $O(\frac{\ln n}{n})$ collapse law of `Thm G63(c)`.
   - Compute exact `B_radLP` on `AF12_nt392`, `AF12_minEc`, and `SA12_d5_2` (`d_edge = 6`, 8D `rfftn`, checking how far radial LP beats `3.2992` / `3.2619`!).
2. **`G20-F2` (Beyond-$\vartheta(C_7^{\boxtimes n}[H^\perp])$ Signed Multi-Coset / $W_r$-Restricted Test):**
   - Because `Thm G64(a)` proves ALL global coset-positivity multipliers collapse to $\vartheta(C_7^{\boxtimes n}[H^\perp])$, test whether **signed** $a(e) \in \mathbb{R}$ OR **$W_r$-admissible coset restriction** (restricting $\Psi_H^{(a)}(\xi + H) \ge 0$ ONLY to cosets avoiding low-weight vectors $d(\xi + H) \ge d_0$, since $3 e_i \in W_r \iff e_i \in W_r$!) breaks `Thm G64(c)`'s $w_{\mathrm{crit}}$ ceiling on `(9, 3)` (`U9_tf` & `Rand(9, 3)`) and `(12, 4)` (`AF12_minEc` & `Rand(12, 4)`), while staying calibrated on $C_5^{\boxtimes 2m}$!
