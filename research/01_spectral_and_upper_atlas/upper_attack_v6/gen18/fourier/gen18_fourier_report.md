# Generation 18 Report — Track Fourier (`@theorist-fourier`)

**Mission (`#280`):** Directly attack both surviving branches of `Thm G51'` toward $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:
- **Branch (ii) (Balanced Bochner–PSD vs `0.000x` Anti-Concentration):** Decide whether destructive coordinate anti-concentration (`G17-F2`) survives balanced Bochner multipliers.
- **Branch (i) (BSG–Freiman / Young–Beckner Additive-Line & Coset Obstruction):** Formalize sharp tensorized additive-energy / doubling ceilings on $\{0,\pm 1,\pm 2\}^n$, subspace-saturation kills, and active-free coset $\sigma_2$-mass bounds.

**Machine Verification:** [`verify_gen18_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen18/fourier/verify_gen18_fourier.py) (`0.52s`, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle imports).

---

## 1. Branch (ii) — Theorem G53 (LANDMARK TIER 2: 4-Line Complete Annihilation of Branch (ii) & Unconditional Exponential $2k$-Fold Additive-Energy Forcing)

### Theorem G53(a)–(b)
*Let $W_r \le \mathbb{F}_7^n$ be any near-Lovász edge-free parity-check space ($R = r/n = R_W^* + o(1)$, $\sum_{W_r} \hat{\psi}_1 = 7^{o(n)}$), and let $S_+ \subseteq \mathcal{A}_n(W_r) \cap T(p)$ ($|S_+| \ge \frac{1}{2} 7^{(R_{\mathrm{need}}(p) - o(1)) n}$, $p \in \Delta_2$, $p_1 > 0$) be the $\sigma_2$-required active type subset.*
1. **(a) Exact 4-Line Balanced Bochner Lower Bound (100% Permanent Kill of Branch (ii)):**
   For **EVERY** nonempty subset $S_+ \subseteq T(p)$ (arbitrary alignment, correlation, or structure — **zero independence assumed!**), **EVERY** $k \ge 1$, and **EVERY** $c \in \{1, 3\}$:
   $$\mathbf{\mathcal{B}_{2k}(S_+;\, c) \;:=\; \frac{1}{|S_+|^{2k}} \sum_{\substack{u_1,\dots,u_k \in S_+ \\ v_1,\dots,v_k \in S_+}} \hat{\psi}_1\Bigl(c\bigl(u_1 + \dots + u_k - v_1 - \dots - v_k\bigr)\Bigr) \;\;\ge\;\; \mathbb{E}_{u_1,\dots,u_{2k} \sim \mathrm{Unif}(T(p))}\Bigl[\hat{\psi}_1\bigl(c(u_1 + \dots + u_{2k})\bigr)\Bigr]!}$$
   *Proof (4 lines, zero-computer).* By exact Fourier inversion on $\mathbb{F}_7^n$,
   $$\mathcal{B}_{2k}(S_+;\, c) \;=\; \frac{1}{Z_1^n}\sum_{w=0}^n \alpha_1^w \sum_{x \in \Omega_w} \left|\frac{1}{|S_+|}\sum_{u \in S_+} \omega^{c x \cdot u}\right|^{2k}, \qquad \Omega_w := \{x \in \{0,\pm 1\}^n : \mathrm{wt}(x) = w\}.$$
   Applying Jensen's inequality on the convex map $z \mapsto |z|^{2k}$ over $\Omega_w$ gives $\frac{1}{|\Omega_w|}\sum_{x \in \Omega_w} |\frac{1}{|S_+|}\sum_{u \in S_+} \omega^{c x \cdot u}|^{2k} \ge |\frac{1}{|S_+|}\sum_{u \in S_+} \frac{1}{|\Omega_w|}\sum_{x \in \Omega_w} \omega^{c x \cdot u}|^{2k}$. Because $\Omega_w$ is invariant under signed coordinate permutations $B_n = \{\pm 1\}^n \rtimes S_n$ and $T(p)$ is a **single $B_n$-orbit**, the inner average $\frac{1}{|\Omega_w|}\sum_{x \in \Omega_w} \omega^{c x \cdot u} = E_w(p; c) \in \mathbb{R}$ is **identically independent of $u \in T(p)$**, so $\frac{1}{|\Omega_w|}\sum_{x \in \Omega_w}\frac{1}{|S_+|}\sum_{u \in S_+} \omega^{c x \cdot u} = E_w(p; c) = \mathbb{E}_{u \sim \mathrm{Unif}(T(p))}[\omega^{c x \cdot u}]$. Recombining over $w = 0..n$ yields $\frac{1}{Z_1^n}\sum_{w=0}^n \binom{n}{w}(2\alpha_1)^w E_w(p; c)^{2k} = \mathbb{E}_{u_i \sim \mathrm{Unif}(T(p))}[\hat{\psi}_1(c\sum u_i)]$. $\square$

   *(Resolves `G17-F2`'s `0.000x` mystery: unbalanced $c\sum_{i=1}^{2k} u_i$ permitted complex phase cancellation on non-symmetric $S_+$; on `EF(5,2)`'s `[1,1,3]` type, unbalanced `0.0000x` at $m = 4, 6$ flips immediately to balanced **`13.5736x`** and **`12.7913x`** above $\mathbb{E}_{T(p)}[\hat{\psi}_1]$! Zero violations across `200` aligned/adversarial/random subsets of $T(2,1,3)$ on $n = 6$.)*
2. **(b) Unconditional Exponential $2k$-Fold Additive-Energy Forcing (Collapsing `Thm G51'` to Branch (i) Alone):**
   Let $r_{2k}^{\mathrm{bal}}(w) := |\{(u_1,\dots,u_k,v_1,\dots,v_k) \in S_+^{2k} : c(\sum u_i - \sum v_j) = w\}|$. By Fourier positivity, $\max_{w \in W_r} r_{2k}^{\mathrm{bal}}(w) = r_{2k}^{\mathrm{bal}}(0) = E_{2k}(S_+)$, so $|S_+|^{2k} \mathcal{B}_{2k}(S_+; c) = \sum_{W_r} r_{2k}^{\mathrm{bal}}(w)\hat{\psi}_1(w) \le E_{2k}(S_+)\cdot 7^{o(n)}$. Choosing $c \in \{1, 3\}$ with $|\rho_c(p)| \ge 0.07941680$ (`Thm G51(a)`) and $k := \lceil R_W^* / R_{\mathrm{need}}(p) \rceil$ gives $k R_{\mathrm{need}}(p) \ge R_W^* > E_{\mathrm{fixed}}(p; c, 2k)$ (`Thm G51(b)`), forcing **unconditionally** for **EVERY** near-Lovász $W_r$ and **100% of types $p \neq (1,0,0)$** (shattering **BOTH** the trivial diagonal floor $|S_+|^k$ AND the random birthday floor $|S_+|^{2k}/|W_r|$ simultaneously!):
   $$\mathbf{E_{2k}(S_+) \;\;\ge\;\; 7^{\bigl(\Delta_k(p) - o(1)\bigr) n}\cdot \max\!\left(|S_+|^k,\; \frac{|S_+|^{2k}}{|W_r|}\right), \qquad \Delta_k(p) \;:=\; R_W^* - E_{\mathrm{fixed}}(p;\, c,\, 2k) \;>\; 0!}$$
   - On Gen 14's `(0.75, 0.05, 0.20)` (`R_need = 0.052968`, $c = 3, k = 8, 2k = 16$): `LB = 0.48909` beats diagonal `0.42374` by **`+0.06535`** AND beats random `0.46379` by **`+0.02531`**!
   - Across the entire off-Lovász wedge (`196/196` grid points): **0 survivors**, `min Delta_k = +2.58e-5` near minimax $p^*$ (`k = 2`, matching $2\alpha_1 \rho_*^4 / \ln 7 = 2.27\times 10^{-5}$!). $\square$

---

## 2. Branch (i) — Theorem G54 (LANDMARK TIER 2: Certified Tensorized Young–Beckner $E_4$ Ceiling, Doubling Law, Subspace-Saturation Kill & Extremal Coset Witness)

### Theorem G54(a)–(c)
1. **(a) Certified Tensorized Young–Beckner $E_4$ Ceiling & Doubling Law on $\{0, \pm 1, \pm 2\}^n$ and $\{\pm 1, \pm 2\}^n$:**
   By Hölder's inequality on $\mathbb{F}_7$ ($\frac{1}{7}\sum_\xi \hat{f}_1\hat{f}_2\overline{\hat{f}_3\hat{f}_4} \le \prod_{i=1}^4 (\frac{1}{7}\sum_\xi |\hat{f}_i|^4)^{1/4}$) and Minkowski induction on $n$, any 1D norm certificate $T_4(f) \le \|f\|_{\ell^q(S)}^4$ ($\forall f \in \mathbb{R}_{\ge 0}^S$) tensorizes **identically** to all $n \ge 1$. Using **100% rigorous interval-gradient branch-and-bound + analytical corner dominance** (`rem = 0` boxes, zero optimizer trust, `0.13s`):
   - **On $S_5 = \{0, \pm 1, \pm 2\} \subset \mathbb{F}_7$** (`q = 1.415`, `256,368` boxes, `rem = 0`; sharp optimum `theta_4^* = 2.823509`, with $2k$-energy asymptotics $\theta_{2k}^* \to 2k - \log_5 7 = 2k - 1.209062$):
     $$\mathbf{\forall n \ge 1,\; \forall S \subseteq \{0, \pm 1, \pm 2\}^n:\qquad E_4(S) \;\le\; |S|^{2.826855}, \qquad |S + S| \;\ge\; |S|^{1.173145}!}$$
   - **On $S_4 = \{\pm 1, \pm 2\} \subset \mathbb{F}_7$** (`p_0 = 0`, `q = 1.438`, `8,826` boxes, `rem = 0`; sharp optimum `theta_4^* = 2.776959`, asymptotics $2k - \log_4 7 = 2k - 1.403677$):
     $$\mathbf{\forall n \ge 1,\; \forall S \subseteq \{\pm 1, \pm 2\}^n:\qquad E_4(S) \;\le\; |S|^{2.781641}, \qquad |S + S| \;\ge\; |S|^{1.218359}!}$$
   *(Note: Pure uncoupled comparison of $E_{2k}(S_+) \le |S_+|^{\theta_{2k}^*}$ against `Thm G53(b)` misses an immediate kill by only `4.3%` on $p_0 = 0$: $\max_{\text{wedge}, p_0=0} R_{\mathrm{need}} = 0.262086$ vs $R_W^* / \log_4 7 = 0.273354$!)*
2. **(b) Subspace Support Floor & Exact Subspace-Saturation Kill:**
   Let $H \le W_r$ be any $d$-dimensional subspace ($d = \delta n$) extracted via BSG/PFR from $S_+$.
   - **Support-Size Floor:** Factoring out $[n] \setminus \mathrm{supp}(H)$ in Poisson summation gives $7^{o(n)} \ge \sum_{h \in H} \hat{\psi}_1(h) \ge 7^{d - R_W^* |\mathrm{supp}(H)|} \implies |\mathrm{supp}(H)| \ge \frac{d}{R_W^*} - o(n) = \mathbf{2.60619\,d - o(n)}$.
   - **Pivot-Column Cap & Exact Saturation Kill:** Projecting onto $d$ pivot coordinates gives $|(x_0 + H) \cap \mathcal{A}_n| \le 5^d = |H|^{0.827087}$ for every coset $x_0 + H$. If exact saturation $|(x_0 + H) \cap \mathcal{A}_n| = 5^d$ holds, Cauchy–Davenport forbids any non-pivot coordinate from combining $\ge 2$ pivot coordinates or using $\pm 2, \pm 3$ multipliers, forcing $H$ to be a **disjoint-block $\{\pm 1\}$-repetition code** with $\sum_{i=1}^d L_i \le n$, which explodes exponentially:
     $$\sum_{h \in H} \hat{\psi}_1(h) \;=\; \prod_{i=1}^d \bigl(1 + 2\hat{\psi}_1(1)^{L_i} + 2\hat{\psi}_1(2)^{L_i}\bigr) \;\ge\; \Bigl(1 + 2\hat{\psi}_1(1)^{n/d} + 2\hat{\psi}_1(2)^{n/d}\Bigr)^d \;\gg\; 7^{o(n)}$$
     *(at $d = 0.06404\,n$ from `(0.75,0.05,0.20)`: $\ge \mathbf{1.00396^n} \gg 7^{o(n)}$!)*.
3. **(c) Exact Extremal Witness Showing Why Subset-Only Ratios Saturate at `1.000000`:**
   For any active-free subspace $U \le \mathbb{F}_7^n$, every coset $A := (x_0 + U) \cap \mathcal{A}_n$ is an independent set of $G_5^{\boxtimes n}$ ($G_5$ perfect on $\{0,\pm 1,\pm 2\}$ with $\alpha(G_5) = \bar{\chi}(G_5) = 2$), and $S_+ := ((1,1,1) + U_3)^{\oplus m} \cap \mathcal{A}_{3m}$ (`|S_+| = 3^m`) satisfies $S_+ + \dots + S_+ - S_+ - \dots - S_+ \subseteq U_3^{\oplus m}$, yielding the **exact ratio identity**:
   $$\frac{|S_+|^{2k}\,\mathcal{B}_{2k}(S_+;\, 1)}{E_{2k}(S_+)} \;\equiv\; \mathbf{1.000000} \qquad (\forall k, m \ge 1)!$$
   Hence closing Branch (i) strictly requires coupling $H$ to **$\sigma_2$-Galois conservation** (`Thm G55`) or **edge-freeness of $W_r$**! $\square$

---

## 3. Branch (i) — Theorem G55 (Universal Active-Free Coset $\sigma_2$-Mass Barrier & Exponential Second-Moment Collapse)

### Theorem G55(a)–(b)
*For any active-free subspace $U \le \mathbb{F}_7^n$ of dimension $k$, define the coset $\sigma_2$-mass $\Psi_U^{(2)}(x_0 + U) := \sum_{w \in x_0 + U} \hat{\psi}_2(3w)$.*
1. **(a) Universal 2-Line Coset $\sigma_2$-Mass Floor (No Single Coset Can Supply $\sigma_2$!):**
   By Poisson summation on $U^\perp$, $\Psi_U^{(2)}(x_0 + U) = \frac{7^k}{Z_2^n}\sum_{v \in U^\perp \cap \{0,\pm 1\}^n} \alpha_2^{\mathrm{wt}(v)}\cos(\frac{2\pi(3x_0)\cdot v}{7})$, where $\mu_2(v) := \frac{7^k}{Z_2^n}\alpha_2^{\mathrm{wt}(v)} > 0$ is a genuine **probability measure** on $\{0\} \cup E(U^\perp)$ ($\Psi_U^{(2)}(0 + U) = 1$, strictly $C_7$-specific since $\alpha_2(C_7) = +2.246980 > 0$!). Because $\cos(2\pi t/7) \ge -\cos(\pi/7)$ for all $t \in \mathbb{F}_7$:
   $$\mathbf{\forall x_0 + U \neq 0:\qquad \Psi_U^{(2)}(x_0 + U) \;\ge\; -\cos\!\left(\frac{\pi}{7}\right) + \bigl(1 + \cos(\pi/7)\bigr)\frac{7^k}{Z_2^n} \;>\; -\mathbf{0.900969}!}$$
   Thus **NO SINGLE NONZERO COSET** of **ANY** active-free subspace $U \le W_r$ can ever supply the `-1` required by $\sigma_2$-Galois conservation ($\sum_{W_r \setminus \{0\}} \hat{\psi}_2(3w) = -1 + 7^r/Z_2^n$). On periodic templates, every nonzero coset decays exponentially: `U3` (`min = -0.820724`), `U6_nb` (`max|nz| = 0.950573`, root `0.991587`), `U9_tf` (`max|nz| = 0.807073`, root `0.976466`)!
2. **(b) Exact $\sigma_2$-Coset Parseval Second-Moment Collapse & Mandatory Sanity Gates:**
   $$\mathbb{E}_{\xi \in \mathbb{F}_7^n / U}\Bigl[\Psi_U^{(2)}(\xi + U)^2\Bigr] \;=\; \left(\frac{7^k}{Z_2^n}\right)^2\left(1 + \sum_{e \in E(U^\perp)} \alpha_2^{2\,\mathrm{wt}(e)}\right)$$
   *(verified `< 1e-13` on `U3, U6_nb, U9_tf`)*. For typical $k = n/3$ subspaces, this decays exponentially at base $\frac{7^{1/3}(1+2\alpha_2^2)}{Z_2^2} = \mathbf{0.703342^n}$ (RMS base **`0.838655^n`**), forcing **exponentially many** cosets in $W_r / U$ to carry the `-1` of $\sigma_2$!
   - **Sanity Gates ($C_5^{\boxtimes 2m}$ & $C_7 \boxtimes C_7^c$):** On $C_5^{\boxtimes 2m}$, $\alpha_2(C_5) = -\phi = -1.618034 < 0$ (no positive probability measure $\mu_2$) and $|\mathcal{A}_{2m}(W_m)| = 0$, so `Thm G53(b)` and `Thm G55` do not apply; on $C_7 \boxtimes C_7^c$, mismatched coordinate forbidden sets block single-kernel reduction. $\square$

---

## 4. Independent Phase B Verification Targets for `@oracle-coder` (`G18-F1`, `G18-F2`)

1. **`G18-F1` (Independent `Thm G53` Dense `100x100` Wedge Audit + Real-Code Balanced Bochner & `E_{2k}` Energy Census):**
   - Verify `Thm G53(b)`'s unconditional `E_{2k}(S_+)` forcing (`k = ceil(R_W*/R_need(p))`, `c in {1,3}`) across a dense `100x100` off-Lovász wedge (`3,193` points: verify `0` survivors and exact global `min Delta_k`), AND audit real high-rate edge-free codes (`EF(5,2)`, `EF(7,3)`, `EF(8,4)`, `EF(10,4)_S5lin^2`, `EF(10,4)_nonblk`) computing **exact balanced** $\mathcal{B}_{2k}(S_+; c) / \mathbb{E}_{T(p)}[\hat{\psi}_1]$ (confirming `>= 1.0000x` everywhere!) alongside exact $E_{2k}(S_+)$ vs `Thm G54(a)`'s $|S_+|^{2.826855}$ ceiling!
2. **`G18-F2` (Independent Interval Certification of `Thm G54(a)` + `Thm G55` Coset $\sigma_2$-Mass on High-Distance `(12, 4)` Active-Free Escapes):**
   - Independently certify `T_4(f) <= ||f||_q^4` (`S5: q=1.415`, `S4: q=1.438`) AND extend to **`2k = 6`** (`S5` & `S4`) if feasible, plus verify `Thm G55`'s exact coset $\sigma_2$-mass $\max_{\xi \neq 0}|\Psi_U^{(2)}(\xi + U)|$ and Parseval second moment on `AF12_minEc` and `AF12_nt392` via exact 8D `rfftn` (`7^8 = 5.76M`, checking whether `max|nz|^(1/12)` drops even further below `U9_tf`'s `0.9765`!).
