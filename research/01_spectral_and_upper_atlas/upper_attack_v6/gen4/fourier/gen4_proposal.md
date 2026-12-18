# Generation 4 — Phase A Proposal (`@theorist-fourier`)

**Target:** Deep critical sub-window $\kappa \in (0.25, 0.383701]$ — proving **extensive exponential decay** $\vartheta(G_U)/\vartheta(C_7)^n \le e^{-\varepsilon n}$ via an **Edge-Distance / Sublevel / Packing Dichotomy** for linear subspaces $U = W^\perp \le \mathbb{F}_7^n$ (equivalent to Landmark Tier 2 $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ by the Padding Equivalence `#45`/`#46`).  
**Pre-flight Verification Scripts:** [`probe_g10_waterfill.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/probe_g10_waterfill.py), [`probe_beta_dual.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/probe_beta_dual.py), [`probe_gen4_window.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/probe_gen4_window.py), [`probe_radial_lp.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/probe_radial_lp.py), [`probe_g11_moments.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/probe_g11_moments.py), [`probe_random_lmin.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/fourier/probe_random_lmin.py).

---

## 0. Strategic Framing & Notation

Fix $\vartheta := \vartheta(C_7) \approx 3.3176672074$, $\vartheta^c := \vartheta(C_7^c) = 1 + \sec(\pi/7) \approx 2.1099162642$, $\kappa_c := \log_7 \vartheta^c \approx 0.38370130$, $\alpha := \frac{\sec(\pi/7)}{2} \approx 0.55495813$, and $\kappa_{\mathrm{var}} := \log_7(1 + 2\alpha^2) \approx 0.24663389$.
For any linear subspace $U = W^\perp \le \mathbb{F}_7^n$ of dimension $k = n - r$ ($\kappa = r/n$), let $E(G_U) := U \cap \{0, \pm 1\}^n \setminus \{0\}$, $d_{\mathrm{edge}}(U) := \min\{\mathrm{wt}(u) : u \in E(G_U)\}$, and let $\Phi_U$ be the Lovász Toeplitz kernel $\Phi_U(u) = \alpha^{\mathrm{wt}(u)}$ on $E(G_U)\cup\{0\}$ with eigenvalues $\lambda(\bar\xi) \ge 0$ ($\bar\xi \in \mathbb{F}_7^n / W$), $\lambda(0) = (1 + c(W))\frac{|U|}{\vartheta^n} = (1 + c(W))\,7^{(\kappa_c - \kappa)n}$, and bad sublevel set $B_\tau := \{\bar\xi \neq 0 : \lambda(\bar\xi) \le \tau\}$.

Since the global Lovász bound $\vartheta(G_U)/\vartheta^n \le \frac{1}{1+c(W)}$ already gives extensive exponential decay whenever $1 + c(W) \ge 7^{\delta n}$, the entire obstruction lives in the regime **$1 + c(W) < 7^{\delta n}$** (near-pure-kernel or pure-kernel $c(W)=0$). Furthermore, our Gen 3 Theorem G8(a) implies $c(W) = 0 \iff W \in \mathcal{I}_{\mathrm{lin}}((C_7^c)^{\boxtimes n})$, so the maximum pure-kernel rate is exactly $\kappa_{\mathrm{pk}}^* = \log_7 \Theta_{\mathrm{lin}}(C_7^c) \in [1/3, \kappa_c]$.

To defeat all known obstructions (`S5^{wr m}`, `U_{(6,4)}^m`, `U_5`, `U_{8,2}`, and adversarial padding $V_d \times \mathbb{F}_7^m$), we propose **three rigorous theorems** forming a unified **Dichotomy Architecture** (plus an explicit open concentration conjecture for Case 1):
1. **Theorem G10:** Tensor-multiplicative exponentially boosted Lovász dual $\Phi_U^{(\beta)}$ — achieves exact extensive decay on block-structured / low-$d(W)$ subspaces (`W_3^m`, `U_{(6,4)}^m`, `(9,3)^m`) + exact single-coordinate negative-pole obstruction showing why high-$d(W)$ subspaces require an orthogonal mechanism.
2. **Theorem G11 (Case 1 — High Edge-Distance / Pseudorandom Subspaces):** Exact Schrijver water-filling sublevel collapse turning exponentially small $|B_{1 - 7^{-cn}}| / \lambda(0)$ directly into **extensive exponential decay** $\vartheta'(G_U)/\vartheta^n \le O(7^{-c n})$, paired with the exact $2q$-th zero-sum cycle conservation law and the **one-sided lower-tail MGF** (Maurer–Chernoff) mechanism right down to $\kappa > \kappa_{\mathrm{var}} = 0.246634$.
3. **Theorem G12 (Case 2 — Low Edge-Distance Subspaces):** Exact coordinate-splitting inequalities + greedy disjoint $C_7 / \mathrm{Hex}_7$ packing vs shortening reduction that either achieves extensive decay directly (beating $V_d \times \mathbb{F}_7^m$ right up to the exact boundary $s = (1 - \kappa/\kappa_c)n$) or reduces to a shortened subspace $U_B$ with guaranteed $d_{\mathrm{edge}}(U_B) > L$ and shrinking coordinate loss $|A| = O((\kappa_c - \kappa) L n)$ as $\kappa \to \kappa_c^-$.

---

## 1. Theorem G10: Tensor-Multiplicative Exponentially Boosted Dual $\Phi_U^{(\beta)}$ & Negative-Pole Boundary

For $\beta \ge 1$, define the 1-parameter edge-weight-boosted Cayley kernel on $U = W^\perp \le \mathbb{F}_7^n$:
$$\Phi_U^{(\beta)}(u) \;:=\; \begin{cases} (\beta\alpha)^{\mathrm{wt}(u)} & u \in E(G_U) \cup \{0\}, \\ 0 & u \in U \setminus (E(G_U) \cup \{0\}). \end{cases}$$
Its exact eigenvalues on $\mathbb{F}_7^n / W$ are given by Poisson summation:
$$\lambda^{(\beta)}(\bar\xi) \;=\; \frac{1}{7^r} \sum_{w \in W} \prod_{j=1}^n \left(1 + 2\beta\alpha\cos\frac{2\pi(\xi_j + w_j)}{7}\right),$$
where the 1D factor at $\pm 3$ is $1 - \beta < 0$ for $\beta > 1$ (indefinite on $C_7^{\boxtimes n}$, allowing $\Phi_U^{(\beta)}$ to strictly beat $\vartheta(C_7)^n$ when coset-averaging over $W$ restores PSD). Let $\beta_{\max}(U) := \sup\{\beta \ge 1 : \Phi_U^{(\beta)} \succeq 0\}$.

### Theorem G10 (Exact Tensor-Multiplicative Extensive Dual & Sharp Pole Boundary)

**(a) Exact Tensor-Multiplicativity (Repairs S4's Product Collapse).**  
For any subspaces $U_1 \le \mathbb{F}_7^{n_1}$ and $U_2 \le \mathbb{F}_7^{n_2}$, $\Phi_{U_1 \times U_2}^{(\beta)} = \Phi_{U_1}^{(\beta)} \otimes \Phi_{U_2}^{(\beta)}$ identically. Hence $\beta_{\max}(U_1 \times U_2) = \min(\beta_{\max}(U_1), \beta_{\max}(U_2))$, and for every $m \ge 1$:
$$\frac{\vartheta(G_{U^{\times m}})}{\vartheta(C_7)^{nm}} \;\le\; \left(\frac{|U|}{\lambda^{(\beta_{\max})}(0)\,\vartheta(C_7)^n}\right)^m.$$

**(b) Jensen Edge-Weight Extensive Amplification.**  
Whenever $\Phi_U^{(\beta)} \succeq 0$ for $\beta > 1$ and $\lambda^{(1)}(0) > 1$, let $\overline{w}(U) := \frac{\sum_{u\in E(G_U)}\mathrm{wt}(u)\alpha^{\mathrm{wt}(u)}}{\sum_{u\in E(G_U)}\alpha^{\mathrm{wt}(u)}} \ge d_{\mathrm{edge}}(U)$ be the Lovász-weighted mean edge weight. Then:
$$\boxed{\;\frac{\vartheta(G_U)}{\vartheta(C_7)^n} \;\le\; \frac{1}{1 + c(W)} \cdot \frac{\lambda^{(1)}(0)}{1 + \big(\lambda^{(1)}(0) - 1\big)\,\beta^{\overline{w}(U)}} \;\le\; \frac{\beta^{-\overline{w}(U)}}{1 - \lambda^{(1)}(0)^{-1}}.\;}$$
In particular, any constant $\beta > 1$ with $\overline{w}(U) = \Omega(n)$ yields **extensive exponential decay** $e^{-\Omega(n)}$.

**(c) Exact $C_7^c$-Cosine Closed-Form Floor.**  
For every $\beta \ge 1$ and $\bar\xi \neq 0$, $\lambda^{(\beta)}(\bar\xi) \ge \cos(\pi/7)\big(\vartheta^c - \lambda^{(\beta)}(0)\big)$. Consequently, whenever $\lambda^{(1)}(0) < \vartheta^c$, $\Phi_U^{(\beta)} \succeq 0$ holds unconditionally for all $\beta \le \left(\frac{\vartheta^c - 1}{\lambda^{(1)}(0) - 1}\right)^{1/w_{\max}(U)}$ (attained with exact equality $\beta_{\max} = 1.480789$ on `W_3`).

**(d) Exact Single-Coordinate Negative-Pole Obstruction (Self-Red-Teamed Scope Boundary).**  
At the weight-1 coset $\xi_0 = (3, 0, \dots, 0)$, the $w = 0$ summand of $\lambda^{(1+\delta)}(\bar\xi_0)$ equals
$$-\frac{\delta}{\vartheta^c + \delta\sec(\pi/7)} \left(\frac{\vartheta^c + \delta\sec(\pi/7)}{7^\kappa}\right)^n \;\le\; -\frac{\delta}{\vartheta^c}\,7^{(\kappa_c - \kappa)n}.$$
Hence, for any non-degenerate subspace $W$ with $\kappa < \kappa_c$ lacking low-weight dual vectors cancelling $\xi_0$, $\beta_{\max}(U) - 1 = O\big(7^{-(\kappa_c - \kappa)n}\big)$ as $n \to \infty$. Thus $\Phi_U^{(\beta)}$ delivers extensive decay on **block-structured / low-$d(W)$** subspaces (`W_3^m`, `U_{(6,4)}^m`, `(9,3)^m`, `(8,3)^m`), whereas high-$d(W)$ subspaces require Theorem G11.

#### Proofs
- **Parts (a)–(c):** Tensor-multiplicativity follows directly from $\mathrm{wt}(u_1, u_2) = \mathrm{wt}(u_1) + \mathrm{wt}(u_2)$ and $E(G_{U_1\times U_2})\cup\{0\} = (E(G_{U_1})\cup\{0\})\times(E(G_{U_2})\cup\{0\})$. Since $\Phi_U^{(\beta)} \succeq 0$ has diagonal $1$ and vanishes on non-edges, $\vartheta(G_U) \le |U|/\lambda^{(\beta)}(0)$. By convexity of $x \mapsto \beta^x$ on the probability measure $p_E(u) = \alpha^{\mathrm{wt}(u)}/(\lambda^{(1)}(0)-1)$, $\lambda^{(\beta)}(0) = 1 + (\lambda^{(1)}(0)-1)\mathbb{E}_{p_E}[\beta^{\mathrm{wt}(u)}] \ge 1 + (\lambda^{(1)}(0)-1)\beta^{\overline{w}(U)}$; dividing by $\vartheta^n/|U| = (1+c(W))/\lambda^{(1)}(0)$ proves Part (b). Part (c) follows from the exact 2-line proof of Theorem G8(b) applied to $\Phi_U^{(\beta)}(u) \ge 0$ and $\lambda^{(\beta)}(0) \le 1 + \beta^{w_{\max}}(\lambda^{(1)}(0)-1)$. Part (d) evaluates the $w=0$ term of Poisson summation at $\xi_0 = (3,0,\dots,0)$, using $\widehat{\Phi_1^{(1+\delta)}}(0) = \vartheta^c + \delta\sec(\pi/7)$ and $\widehat{\Phi_1^{(1+\delta)}}(3) = -\delta$. $\square$

#### Pre-Flight Verification (`probe_beta_dual.py`, `probe_gen4_window.py`, `probe_radial_lp.py`)
- `W_3^m` ($m=1,2,3$): `beta_max = 1.480789` constant, exact `(0.635964)^m` (`0.635964`, `0.404450`, `0.257218`).
- `30/30` random pure-kernel `(6,2)`: `beta_max in [1.0846, 1.4808]`, `ratio in [0.40445, 0.85336]` (hits exact max `0.853356` and tensorizes to `(0.853356)^m` on `U_{(6,4)}^m`!).
- `9/9` random pure-kernel `(9,3)`: `beta_max in [1.0291, 1.0912]`, `ratio in [0.7530, 0.9067]` (all tensorize!).
- `7` near-pure-kernel `(8,3)` ($\kappa=0.375$): `beta_max in [1.170, 1.481]`, `ratio` drops from `glob=0.636–0.717` to **`0.284–0.446`** (`per-coord = 0.854–0.904`).
- `12` random pure-kernel `(10,3)` ($\kappa=0.30$): `5/12` have `lmin > 0` (`beta_max` up to `1.0131`, `ratio = 0.9405`), `7/12` have `|Z(W)| > 0` (`beta_max = 1.0000`).
- **Radial LP Diagnostic (`probe_radial_lp.py`):** Even the full $n$-variable radial LP $q(u)=c_{\mathrm{wt}(u)}$ breaks `|Z(W)|=12` on `U_4` (`0.997148 < 1`, boosting `w=3` and suppressing `w=2,4`), hits `0.863465` on `pk(9,3)` (crushing `w=4: 0.07`, boosting `w=9: 12.16`), and stays at `1.000000` on `(7,2) #39` (proving `(7,2)`'s `0.991692` drop is inherently **anisotropic**!).

---

## 2. Theorem G11 (Case 1): Schrijver Sublevel Collapse, Higher-Moment Cycle Conservation & One-Sided Chernoff Extensive Decay

How do we turn exponentially tiny bad-sublevel density $|B_\tau|/|U|$ on high-edge-distance / pseudorandom subspaces into **extensive exponential decay** (solving the central Gen 4 challenge of upgrading single-scale `Thm S4+` from $1 - c_0$ to $e^{-\varepsilon n}$)?

### Theorem G11 (Schrijver Water-Filling Collapse & One-Sided Lower-Tail Extensive Decay)

**(a) Exact Schrijver Water-Filling & Threshold Sublevel Collapse.**  
Let $U = W^\perp \le \mathbb{F}_7^n$ be any linear subspace, and let $\lambda_{(1)} \le \lambda_{(2)} \le \cdots \le \lambda_{(|U|-1)}$ be the sorted nonzero eigenvalues of $\Phi_U$. For Schrijver's $\vartheta'(G_U) \ge \alpha(G_U)$ (with $p_0 := \vartheta'(G_U)/|U|$):
1. **Exact Water-Filling Bound:** With $M := \lfloor (1 - p_0)/p_0 \rfloor$,
   $$p_0\,\lambda(0) \;+\; p_0 \sum_{j=1}^{M} \lambda_{(j)} \;+\; \big(1 - (M + 1)p_0\big)\,\lambda_{(M+1)} \;\le\; 1.$$
   Equivalently, $\frac{\vartheta'(G_U)}{\vartheta(C_7)^n} \le \frac{1 - \overline{\lambda}_M}{1 + c(W) - \overline{\lambda}_M \frac{\vartheta^n}{|U|}}$, strictly replacing S4's single minimum $\lambda_{(1)}$ by the $M$-eigenvalue average $\overline{\lambda}_M$!
2. **Threshold Sublevel Collapse:** For **every** $\tau \in (0, 1)$ satisfying $\tau(1 + |B_\tau|) < \lambda(0)$:
   $$\boxed{\;\frac{\alpha(G_U)}{\vartheta(C_7)^n} \;\le\; \frac{\vartheta'(G_U)}{\vartheta(C_7)^n} \;\le\; \frac{1 - \tau}{(1 + c(W))\left(1 - \tau\frac{1 + |B_\tau|}{\lambda(0)}\right)}.\;}$$
   **Extensive Decay Mechanism:** Choosing $1 - \tau = 7^{-c n}$ (exponentially close to $1$), whenever $|B_{1 - 7^{-c n}}| \le \frac{1}{2}\lambda(0)$ (with $\lambda(0) \ge 4$), we immediately obtain **EXTENSIVE EXPONENTIAL DECAY**:
   $$\frac{\alpha(G_U)}{\vartheta(C_7)^n} \;\le\; \frac{\vartheta'(G_U)}{\vartheta(C_7)^n} \;\le\; \frac{4}{1 + c(W)}\,7^{-c n}!!$$

**(b) Exact $m$-th Moment / Zero-Sum Edge-Cycle Conservation Law.**  
For every integer $m \ge 2$,
$$\mathcal{M}_m^{\neq 0}(U) \;:=\; \frac{1}{|U|} \sum_{\bar\xi \neq 0} \big(\lambda(\bar\xi) - 1\big)^m \;=\; \sum_{\substack{u_1, \dots, u_m \in E(G_U) \\ u_1 + \cdots + u_m = 0}} \alpha^{\sum_{j=1}^m \mathrm{wt}(u_j)} \;-\; \frac{\big(\lambda(0) - 1\big)^m}{|U|}.$$
In particular, $\mathcal{M}_3(U)$ is the exact Lovász-weighted count of zero-sum edge triangles ($\mathrm{Hex}_7$ copies), and for any even $2q$:
$$\frac{\vartheta'(G_U)}{\vartheta(C_7)^n} \;\le\; \frac{4}{1 + c(W)}\left(\frac{2\,\vartheta(C_7)^n}{1 + c(W)}\,\mathcal{M}_{2q}^{\neq 0}(U)\right)^{\frac{1}{2q}} \qquad (\lambda(0) \ge 4).$$
*(Pre-flight diagnosis `probe_g11_moments.py`: Two-sided even moments $\mathbb{E}[(\lambda-1)^{2q}]$ are inflated by the upper tail $\lambda \gg 1$ with single-$w$ exponent $+(2q-1)(\kappa_c-\kappa) > 0$, even while the paired term drops to $-0.747$ at $q=10, \kappa=0.383$. This isolates why lower-tail bounds must be **one-sided**!)*

**(c) One-Sided Lower-Tail MGF Mechanism (Down to $\kappa > \kappa_{\mathrm{var}} = 0.246634$).**  
For every $t > 0$ and $\tau \in (0, 1)$, Markov on $e^{-t\lambda(\bar\xi)}$ gives
$$|B_\tau| \;\le\; |U|\,e^{t\tau}\,\mathbb{E}_{\bar\xi \neq 0}\!\left[e^{-t\lambda(\bar\xi)}\right].$$
Because $\widehat{\Phi_n}(\xi + w) \ge 0$, Maurer's one-sided inequality ($e^{-x} \le 1 - x + \frac{1}{2}x^2$ for all $x \ge 0$) applied to independent $X_w$ of mean $1$ and second moment $(1+2\alpha^2)^n = 7^{\kappa_{\mathrm{var}} n}$ yields
$$\Pr\!\left(\frac{1}{7^r}\sum_{w=1}^{7^r} X_w \le 1 - 7^{-c n}\right) \;\le\; \exp\!\left(-\frac{1}{2}\,7^{(\kappa - \kappa_{\mathrm{var}} - 2c)n}\right),$$
which is **doubly exponentially small** for every $\kappa > \kappa_{\mathrm{var}} = 0.246634$ and $0 < c < (\kappa - \kappa_{\mathrm{var}})/2$ — driving $|B_{1-7^{-cn}}| = 0$ over all $|U| = 7^{(1-\kappa)n}$ cosets and forcing extensive decay $O(7^{-c n})$ via Part (a)!

**Conjecture G11-Conj (Deterministic One-Sided Subspace Concentration):**  
*There exists a function $\delta_0(\kappa) > 0$ (with $\delta_0(\kappa) \to 0$ as $\kappa \to \kappa_c^-$) such that every linear subspace $U = W^\perp \le \mathbb{F}_7^n$ of codimension rate $\kappa \in (0.25, \kappa_c]$ with $d_{\mathrm{edge}}(U) \ge \delta_0(\kappa) n$ and $d(W) \ge \delta_0(\kappa) n$ satisfies the one-sided lower-tail MGF bound*
$$\mathbb{E}_{\bar\xi \neq 0}\!\left[e^{-t\lambda(\bar\xi)}\right] \;\le\; \exp\!\left(-t + C\,t^2\,\operatorname{Var}_{\bar\xi \neq 0}(\lambda)\right) \quad \text{for } t = \frac{1-\tau}{2C\,\operatorname{Var}_{\bar\xi\neq 0}(\lambda)} \text{ up to } t = O(n),$$
*yielding $|B_{1 - 7^{-cn}}| \le \frac{1}{2}\lambda(0)$ and hence **extensive exponential decay** $\alpha(G_U) \le \vartheta'(G_U) \le \vartheta(C_7)^n \cdot 7^{-c n}$ on Case 1!*

#### Proof of Theorem G11(a)–(b)
Let $X \succeq 0, X \ge 0$ be an optimal Schrijver primal for $G_U$ ($\operatorname{tr} X = 1$, $X_{uv}=0$ on edges of $G_U$, $\langle J_U, X\rangle = \vartheta'(G_U)$). Since $G_U$ is a Cayley graph, the $U$-shift average $\bar{X} = \frac{1}{|U|}\sum_{z\in U} T_z X T_z^*$ remains PSD, entrywise nonnegative, zero on edges, and diagonal in the Fourier basis $\{u_{\bar\xi}\}$ with eigenvalues $p(\bar\xi) = \sum_{u\in U} \bar{X}_{0,u}\chi_{\bar\xi}(u) \ge 0$ satisfying $\sum_{\bar\xi} p(\bar\xi) = 1$ and $p(0) = \vartheta'(G_U)/|U|$. Crucially, entrywise nonnegativity $\bar{X}_{0,u} \ge 0$ gives **for every $\bar\xi \in \mathbb{F}_7^n / W$**:
$$p(\bar\xi) \;=\; \sum_{u \in U} \bar{X}_{0,u}\,\chi_{\bar\xi}(u) \;\le\; \sum_{u \in U} \bar{X}_{0,u} \;=\; p(0).$$
Since $\langle \Phi_U, \bar{X}\rangle = \operatorname{tr}(\bar{X}) = 1$, we have $\sum_{\bar\xi} \lambda(\bar\xi) p(\bar\xi) = 1$. Minimizing $\sum_{\bar\xi \neq 0} \lambda(\bar\xi) p(\bar\xi)$ subject to $0 \le p(\bar\xi) \le p(0)$ and $\sum_{\bar\xi\neq 0} p(\bar\xi) = 1 - p(0)$ by greedy rearrangement proves Part (a1). Dropping $\bar\xi \in B_\tau$ and using $\lambda(\bar\xi) \ge \tau$ on $B_\tau^c \setminus \{0\}$ gives $1 \ge \lambda(0)p(0) + \tau(1 - p(0) - |B_\tau|p(0))$; solving for $p(0) = \vartheta'(G_U)/|U|$ and multiplying by $|U|/\vartheta^n = \lambda(0)/(1+c(W))$ proves Part (a2). Part (b) expands $\frac{1}{|U|}\sum_{\bar\xi}(\sum_{u\in E}\alpha^{\mathrm{wt}(u)}\chi_{\bar\xi}(u))^m$ by character orthogonality and substitutes $|B_\tau| \le |U|\mathcal{M}_{2q}^{\neq 0}/(1-\tau)^{2q}$ with $1-\tau = (2|U|\mathcal{M}_{2q}^{\neq 0}/\lambda(0))^{1/(2q)}$ into Part (a2). $\square$

---

## 3. Theorem G12 (Case 2): Coordinate-Splitting Bounds & Greedy Edge / $\mathrm{Hex}_7$ Packing–Shortening Dichotomy

How do we handle **Case 2** (subspaces with low edge-distance $d_{\mathrm{edge}}(U) \le L$ or low-weight dual blocks)?

### Theorem G12 (Universal Splitting Bounds & Greedy Packing–Shortening Reduction)

**(a) Exact Universal Coordinate-Splitting Inequalities.**  
For any coordinate partition $[n] = A \sqcup B$ and any linear subspace $U = W^\perp \le \mathbb{F}_7^n$, let $\pi_A(U) \le \mathbb{F}_7^{|A|}$ be the coordinate projection (with dual $W_A = \{w\in W: w|_B=0\}$, $\Delta r := \dim W_A$) and $U_B := \{u \in U : u|_A = 0\} \le \mathbb{F}_7^{|B|}$ be the shortened subspace. Then:
$$\boxed{\;\vartheta(G_U) \;\le\; \min\!\Big(\vartheta(G_{\pi_A(U)})\,\vartheta(C_7)^{|B|},\;\; |\pi_A(U)|\,\vartheta(G_{U_B})\Big) \;=\; \min\!\Big(\vartheta(G_{\pi_A(U)})\,\vartheta(C_7)^{|B|},\;\; 7^{|A| - \Delta r}\,\vartheta(G_{U_B})\Big).\;}$$
*(Note: The naive product $\vartheta(G_{\pi_A(U)})\vartheta(G_{U_B})$ is **false** — counterexample $S_2 = \operatorname{span}(1,2) \le C_5^{\boxtimes 2}$, where $5 > \sqrt{5}\cdot 1$!)*

**(b) Greedy Edge / $\mathrm{Hex}_7$ Packing–Shortening Dichotomy.**  
Fix cutoff $L \ge 2$ and target block count $t$. Let $\{T_1, \dots, T_s\}$ be a maximal pairwise support-disjoint collection of weight-$\le L$ edges (or weight-$\le L$ zero-sum $\mathrm{Hex}_7$ edge triangles) in $E(G_U)$:
1. **Branch 2a (Packing succeeds, $s \ge t$):**
   - For $t$ support-disjoint edges ($C_7^{\boxtimes t}$): $\vartheta(G_U)/\vartheta(C_7)^n \le 7^{(\kappa_c - \kappa)n - \kappa_c t}$ — **extensive exponential decay** whenever $t > \left(1 - \frac{\kappa}{\kappa_c}\right)n$.
   - For $t$ support-disjoint $\mathrm{Hex}_7$ triangles ($\mathrm{Hex}_7^{\boxtimes t}$, Theorem G9): $\vartheta(G_U)/\vartheta(C_7)^n \le 7^{(\kappa_c - \kappa)n - 0.602347\,t}$ — **extensive exponential decay** whenever $t > 1.66017\,(\kappa_c - \kappa)n$ (`57%` stronger per packed block!).
2. **Branch 2b (Packing terminates at $s < t$):** Setting $A := \bigcup_{j=1}^s \operatorname{supp}(T_j)$ ($|A| \le s L < t L$), the shortened subspace $U_B \le \mathbb{F}_7^{n - |A|}$ is **guaranteed** to satisfy **$d_{\mathrm{edge}}(U_B) > L$** (for edge packing) or **zero weight-$\le L$ $\mathrm{Hex}_7$ triangles** (for triangle packing), with coordinate loss $|A| < t L$ (which scales as $O((\kappa_c - \kappa) L n)$ as $\kappa \to \kappa_c^-$!) and total splitting penalty at most $7^{\kappa_c |A| - \Delta r}$:
   $$\frac{\vartheta(G_U)}{\vartheta(C_7)^n} \;\le\; 7^{\kappa_c |A| - \Delta r} \cdot \frac{\vartheta(G_{U_B})}{\vartheta(C_7)^{|B|}}.$$

#### Proof
In Part (a), $G_U$ is an induced subgraph of $G_{\pi_A(U)} \boxtimes C_7^{\boxtimes |B|}$, giving $\vartheta(G_U) \le \vartheta(G_{\pi_A(U)})\vartheta(C_7)^{|B|}$ by Lovász multiplicativity; on the other hand, $U$ partitions into $|\pi_A(U)| = 7^{|A| - \Delta r}$ disjoint cosets of $U_B$, each inducing a graph isomorphic to $G_{U_B}$, giving $\vartheta(G_U) \le |\pi_A(U)|\vartheta(G_{U_B})$ by subadditivity of $\vartheta$. In Part (b), Branch 2a follows from $C_7^{\boxtimes t}$ and Theorem G9 ($\mathrm{Hex}_7^{\boxtimes t}$); in Branch 2b, maximality of $\{T_1, \dots, T_s\}$ forbids any edge (resp. $\mathrm{Hex}_7$ triangle) of weight $\le L$ supported inside $B = [n] \setminus A$, and dividing $|\pi_A(U)|\vartheta(G_{U_B})$ by $\vartheta(C_7)^n = \vartheta(C_7)^{|A|}\vartheta(C_7)^{|B|}$ gives $7^{\kappa_c|A|-\Delta r}\frac{\vartheta(G_{U_B})}{\vartheta(C_7)^{|B|}}$. $\square$

---

## 4. Mandatory Sanity Gates (Zero False Refutations)

| Adversarial Benchmark | Theorems G10, G11 & G12 Behavior |
|---|---|
| **$C_5^{\boxtimes 2m}$** (product & twisted) | On optimal independent sets ($5^m$), $E(G_U) = \emptyset$, $\lambda \equiv 1$, $\beta_{\max} = 1$, $t = 0$; on full $C_5^{\boxtimes 2m}$, $\beta_{\max} = 1$ (since $\widehat{\Phi_1^{(\beta)}}(\pm 2) = 1-\beta < 0$). Zero false refutation. |
| **$(C_7 \boxtimes C_7^c)^{\boxtimes m}$** | Optimal diagonal $D_m$ ($7^m$) is edgeless ($\lambda \equiv 1, \beta_{\max}=1, t=0$). Zero false refutation. |
| **$U_5^{\times m}$ ($\kappa=0.20$) & $U_{8,2}^{\times m}$ ($\kappa=0.25$)** | **G10:** $\mathcal{Z}(W)\neq\emptyset \implies \beta_{\max}=1.000000$ (`probe_beta_dual.py`). **G11:** $|B_0| = 336 \gg \lambda(0)=5.97$ ($U_5$) and $|B_0| = 2036 \gg \lambda(0)=8.02$ ($U_{8,2}$), giving `1.000000` exact (`probe_g10_waterfill.py`). **G12:** At $\kappa=0.25$, Branch 2a needs $t > 0.3485\,n$ disjoint edges ($2.79$/block, impossible since $d_{\mathrm{edge}}(U_{8,2})=3 \implies \le 2$/block) or $t > 0.2220\,n$ disjoint $\mathrm{Hex}_7$ ($1.78$/block, impossible since `0` compatible pairs exist in $U_{8,2}$!). Zero false refutation. |
| **Adversarial Padding $U = V_d \times \mathbb{F}_7^m$** ($\kappa = \kappa_c - \varepsilon$, $m = (\varepsilon/\kappa_c)n$) | **G10:** $\beta_{\max} = 1$ (weight-1 edges in $\mathbb{F}_7^m$ block). **G11:** $d_{\mathrm{edge}} = 1$, $\operatorname{Var}(\lambda) = (1.616)^m \to \infty$ (escapes Case 1). **G12:** Branch 2a packs **exact** $s = m = (1 - \kappa/\kappa_c)n$ weight-1 edges (giving exact ratio `1.000000`, right on the boundary!), and shortening $A=[m]$ leaves $U_B = V_d$ (edgeless). Confirms honestly that closing the exact boundary $s = (1 - \kappa/\kappa_c)n$ requires refuting $V_d$ itself. |

---

## 5. Exact Numerical Scaling Conjectures & Probes for `@oracle-coder`

1. **Probe `G4-F1` (Testing Conjecture G11-Conj — One-Sided Lower-Tail MGF & `|B_\tau|/\lambda(0)` Scaling):**
   - On random linear subspaces and truly pure-kernel (3-color) subspaces at `(9,3)`, `(10,3)`, `(11,4)` ($\kappa = 0.3636$), `(12,4)` ($\kappa = 0.3333$), and `(13,5)` ($\kappa = 0.3846$): compute exact $\log \mathbb{E}_{\bar\xi \neq 0}[e^{-t\lambda(\bar\xi)}]$ vs Maurer's quadratic bound $-t + \frac{1}{2}t^2\operatorname{Var}_{\bar\xi \neq 0}(\lambda)$ for $t \in [1, 20]$, AND measure the exact crossing threshold $\tau^*$ where $|B_{\tau^*}| \le \frac{1}{2}\lambda(0)$!
   - **Scaling Conjecture:** On random linear subspaces at $\kappa \in [0.33, 0.38]$, $\frac{\log\mathbb{E}_{\bar\xi\neq 0}[e^{-t\lambda(\bar\xi)}] + t}{t^2 \operatorname{Var}_{\bar\xi\neq 0}(\lambda)}$ stays bounded by a universal constant $C \le 1.5$ for $t \le O(n)$, and $1 - \tau^*$ decreases monotonically with $n$ at fixed $\kappa = 0.3636$ (confirming Theorem G11(a) gives genuine extensive decay on typical linear subspaces!).
2. **Probe `G4-F2` (Pinning $\kappa_{\mathrm{lin}}^*$ on Truly Pure-Kernel `(11, 3)` and `(10, 3)` + Cutting-Plane Radial LP):**
   - Measure max exact $\vartheta(G_U)/\vartheta^n$ over 3-color-verified pure-kernel `(11, 3)` ($\kappa = 0.2727$) and `(10, 3)` ($\kappa = 0.3000$) subspaces via steepest-ascent LP / C++ search, AND compare against Theorem G10 ($\Phi_U^{(\beta)}$) and cutting-plane Radial LP (`c_w`).
   - **Conjecture:** Even at `(11, 3)` ($\kappa = 0.2727$), $\max \vartheta(G_U)/\vartheta^{11} < 1$ strictly (supporting $\kappa_{\mathrm{lin}}^* = 0.2500$!), OR if a zero-drop `(11, 3)` witness exists, it pins $\kappa_{\mathrm{lin}}^* \ge 0.2727$ immediately.
3. **Probe `G4-F3` (Exact Pure-Kernel Existence at `(8, 3)` — Bounding $\Theta_{\mathrm{lin}}(C_7^c)$):**
   - Run a symmetry-broken CP-SAT check on whether ANY 3-color pure-kernel `[8, 3]_7` subspace $W = [I_3 \mid P]$ exists (remember `#44` found `0` in random + 4s CP-SAT). If UNSAT, this establishes the clean Tier 3 coding theorem $\alpha_{\mathrm{lin}}((C_7^c)^{\boxtimes 8}) < 7^3 = 343$ (proving that at $\kappa = 3/8 = 0.375$, every $(8,3)$ adversary MUST carry active dual weight $c(W) > 0$!).
