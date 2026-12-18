# Generation 14 Phase A Proposal (`@theorist-fourier`)

**Target:** Global asymptotic upper bounds for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7) \approx 3.3176672074$ ($R^* = \log_7\vartheta(C_7) \approx 0.61629870$, $R_W^* = 1 - R^* \approx 0.38370130$) via 2-vector / multi-vector additive subspace closure, Fano–Galois 3-body bispectrum (`#207`), and `G13-F2(a)` low-weight dual ghost elimination.  
**Machine Verification:** [`verify_gen14_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/fourier/verify_gen14_phase_a.py) (`0.5s`, `-u -W error`, exit `0`, single-threaded, `2 GiB`).

---

## 0. Setup & Primal Coset Probability Measures ($C_7$ vs $C_5$)

Let $V_n = W_r^\perp \le \mathbb{F}_7^n$ be a linear independent set in $C_7^{\boxtimes n}$ ($V_n \cap \{0, \pm 1\}^n = \{0^n\}$, $\dim W_r = r$), with active dual set $\mathcal{A}_n(W_r) := (W_r \setminus \{0\}) \cap \{0, \pm 1, \pm 2\}^n$ and Galois weights $\alpha_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958 > 0$, $\alpha_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.246980 > 0$, $Z_i := 1 + 2\alpha_i$ ($Z_1 \approx 2.109916$, $Z_2 \approx 5.493959$).

On the quotient group $G_r := \mathbb{F}_7^n / V_n$ ($|G_r| = 7^r$), define the two **primal coset distributions**:
$$A_1(\bar{x}) := \frac{1}{Z_1^n}\!\sum_{y \in (x + V_n)\cap\{0,\pm 1\}^n}\!\alpha_1^{\mathrm{wt}(y)}, \qquad \widetilde{A}_2(\bar{x}) := \frac{1}{Z_2^n}\!\sum_{y \in (3^{-1}x + V_n)\cap\{0,\pm 1\}^n}\!\alpha_2^{\mathrm{wt}(y)}.$$
Because **BOTH** $\alpha_1(C_7) > 0$ **AND** $\alpha_2(C_7) > 0$, BOTH $A_1 \ge 0$ and $\widetilde{A}_2 \ge 0$ are genuine **probability distributions** on $G_r$ ($\sum_{\bar{x}\in G_r} A_1(\bar{x}) = \sum_{\bar{x}\in G_r} \widetilde{A}_2(\bar{x}) = 1$, $A_1(\bar{0}) = Z_1^{-n}$, $\widetilde{A}_2(\bar{0}) = Z_2^{-n}$), whose exact Fourier transforms on $W_r = G_r^*$ are:
$$\widehat{A_1}(w) = \hat{\psi}_1(w), \qquad \widehat{\widetilde{A}_2}(w) = \hat{\psi}_2(w) \qquad (\forall w \in W_r).$$
*(Crucial $C_5$ contrast: on $C_5$, $\alpha_2(C_5) = \frac{1}{2\cos(3\pi/5)} = -\frac{\sqrt{5}+1}{2} \approx -1.618034 < 0$, so NO second nonnegative coset measure $\widetilde{A}_2 \ge 0$ exists on $C_5$, and $\mathrm{QR}_5 = \{1, 4\}$ lacks a 3-term Fano relation $1 + 2 + 4 \equiv 0 \pmod 7$!)*

---

## 1. Front A — Theorem G39 (LANDMARK TIER 2 BARRIER: Universal $\mathrm{GL}_k(\mathbb{F}_p)$-Averaged Multi-Vector Product Barrier & Higher-Order Bochner Collapse)

Before attempting 2-vector/plane lifts of Delsarte/Lovász or Bochner bounds, we first prove **precisely which multi-vector extensions CANNOT beat $\vartheta(C_7)$ asymptotically**, sealing the natural biweight / $k$-vector / $2m$-fold Hölder traps!

### Theorem G39(a) (Universal $\mathrm{GL}_k(\mathbb{F}_p)$-Averaged $k$-Vector Product Certificate Barrier)
*Let $p \ge 5$ be prime, $k \ge 1$ be any integer, and $f: \mathbb{F}_p^k \to \mathbb{R}$ be any **even** function ($f(-x) = f(x)$, so $\widehat{f}: \mathbb{F}_p^k \to \mathbb{R}$ is real) with $f(0) = 1$ and $\mathrm{supp}(f) \subseteq \{0, \pm 1\}^k$ (or any $k$-variable forbidden support $\Omega \subseteq \mathbb{F}_p^k$ whose Delsarte optimum is $(1+2\alpha_1(C_p))^k$, e.g. the 17-point lexicographic support $\Omega_{17}$ of $C_7 \circ C_7$). For any linear independent set $V_n = W_r^\perp \subset C_p^{\boxtimes n}$, $\mathrm{GL}_k(\mathbb{F}_p)$-invariance of $W_r^k$ yields*
$$1 = \frac{|V_n|^k}{p^{kn}} \sum_{U \in W_r^k} \overline{\widehat{F}}(U), \qquad \overline{\widehat{F}}(U) := \frac{1}{|\mathrm{GL}_k(\mathbb{F}_p)|}\sum_{M \in \mathrm{GL}_k(\mathbb{F}_p)} \prod_{j=1}^n \widehat{f}(M U_j).$$
*If $\overline{\widehat{F}}(U) \ge 0$ for **all** $n \ge 1$ and **all** $U \in (\mathbb{F}_p^k)^n$, then **$\widehat{f}(z) \ge 0$ for EVERY $z \in \mathbb{F}_p^k$**, forcing $\widehat{f}(0) \le (1 + 2\alpha_1(C_p))^k$ and asymptotic rate bound $\ge \vartheta(C_p)$.*

**Proof (6 lines, 100% self-contained).**
1. Suppose for contradiction $\widehat{f}(z_0) < 0$ for some $z_0 \in \mathbb{F}_p^k \setminus \{0\}$. Let $S_+ := \{z \neq 0 : \widehat{f}(z) \neq 0\} \neq \emptyset$ and let $H_L := \{M \in \mathrm{GL}_k(\mathbb{F}_p) : |\widehat{f}(Mz)| = |\widehat{f}(z)| \;\forall z\}$ be the magnitude-stabilizer of $\widehat{f}$.
2. Set $L(z) := \ln|\widehat{f}(z)|$ on $S_+$ and pick $C > -\min_{z \in S_+} L(z)$ so $w_z := L(z) + C > 0$ on $S_+$. For every $M$ with $M(S_+) = S_+$, $\sum_{S_+} w_z L(Mz) = \sum_{S_+} L(z)L(Mz) + C\sum_{S_+} L(z) \le \sum_{S_+} L(z)^2 + C\sum_{S_+} L(z)$ by Cauchy–Schwarz, with equality **iff** $M \in H_L$; if $M(S_+) \not\subseteq S_+$, some factor vanishes. Rational approximation of $w_z$ cleared to **even positive integers** $2m_z \in 2\mathbb{Z}_{>0}$ on $S_+$ yields a base multiset $B_0$ with $A := \prod_{z \in S_+} \widehat{f}(z)^{2m_z} > 0$ and $\prod_{z \in S_+} |\widehat{f}(Mz)|^{2m_z} \le \rho A$ for all $M \notin H_L$ (for some $\rho \in [0, 1)$).
3. Let $O := \{M z_0 : M \in H_L\} \subseteq S_+$ be the $H_L$-orbit of $z_0$. Every $w \in O$ satisfies $\widehat{f}(w) = \alpha\,\sigma(w)$ with $\alpha := |\widehat{f}(z_0)| > 0$, $\sigma(w) \in \{\pm 1\}$, and $\sigma(z_0) = -1$. Hence for every $M \in H_L$, $\{Mw : w \in O\} = O$ contains $z_0$, giving the exact 1-line orbit-sign identity:
   $$|H_L| + \sum_{\emptyset \neq S \subseteq O}\left(\sum_{M \in H_L}\prod_{w \in S}\sigma(Mw)\right) \;=\; \sum_{M \in H_L}\prod_{w \in O}\bigl(1 + \sigma(Mw)\bigr) \;=\; 0.$$
   Thus there exists a nonempty subset $S \subseteq O$ with $\sum_{M \in H_L}\prod_{w \in S}\sigma(Mw) \le -1$.
4. Letting $U^{(t)} \in (\mathbb{F}_p^k)^{n_t}$ consist of $t$ copies of $B_0$ plus one copy of $S$:
   $$\frac{|\mathrm{GL}_k(\mathbb{F}_p)|}{A^t \alpha^{|S|}}\,\overline{\widehat{F}}(U^{(t)}) \;\le\; -1 + |\mathrm{GL}_k(\mathbb{F}_p)|\!\left(\frac{\max|\widehat{f}|}{\alpha}\right)^{\!|S|} \rho^t \;<\; 0 \qquad (\text{all sufficiently large } t),$$
   contradiction! Therefore $\widehat{f} \ge 0$ everywhere, and Delsarte/Lovász optimality on $C_p^{\boxtimes k}$ gives $\widehat{f}(0) \le (1 + 2\alpha_1(C_p))^k$. $\square$

*(Finite-$n$ explanation verified in `verify_gen14_phase_a.py` §1: on $C_7^{\boxtimes 2}$, the non-factoring kernel $(b_1, b_2, b_3) = (0.8297, -0.6739, 2.0109)$ satisfies $\overline{\widehat{F}} > 0$ on ALL $n=2$ orbits with $\widehat{f}(0,0) = 6.9928 \to 7$ — matching exact $\alpha_{\mathrm{lin}}(C_7^2) = 7$ — yet already fails at $n = 3$ on $U=(1,5,4), V=(2,0,4)$ with $\overline{\widehat{F}} = -2.8183 < 0$; on $C_5^{\boxtimes 2}$, the Lovász product is already exact at $\widehat{f}(0,0) = 5$!)*

### Proposition G39(b) (Higher-Order Bochner & $2m$-Fold Subspace Hölder Collapse)
1. **Cross-Scaling Block Bochner Collapse:** Any finite PSD combination $\sum_{a, b \in \{1, 2, 3\}} W_{ab}\,\hat{\psi}_1(a u - b v)$ evaluated against a single product test vector $g(x) = \prod_j g_1(x_j)$ yields a 3-term exponential sum dominated asymptotically by $\max_{a \in \{1, 2, 3\}} |\beta_a|^n$, recovering the exact same single-type ceiling $R_{\mathrm{PSD}}(p)$ of `Thm G36(a)`.
2. **$2m$-Fold Subspace Hölder Monotonicity:** For any symmetric $S \subseteq W_r(p)$ ($-S = S$), subspace closure gives $\mathbb{E}_{x \sim \psi_1}[Z(cx)^{2m}] \le (1 + c(W_r))/|S|$ for every $m \ge 1$ ($Z(x) := \widehat{\mathbf{1}_S}(x)/|S| \in [-1, 1]$). Because $|Z(x)|^{2m} \le Z(x)^2$ pointwise, applying Hölder $(2m, \frac{2m}{2m-1})$ is strictly monotone-weaker in $m \ge 1$ (e.g., on `(0.75, 0.05, 0.20)`: `m=1: 0.13872 < m=2: 0.20531 < m=5: 0.31498 -> R_W^* = 0.38370`).

---

## 2. Front A — Theorem G40 (LANDMARK TIER 2: Exact Dual Fano–Galois 3-Body Identity, All-6-Lines Sumset Hierarchy & $C_7$-Specific $\hat{\psi}_2$ Bochner Forcing)

Escaping `Thm G39`, we exploit the **two strictly $C_7$-specific structures absent on $C_5$**: (i) $\alpha_2(C_7) > 0 \implies \widetilde{A}_2 \ge 0$ is a second primal coset probability measure and $K^{(2)}(u, v) := \hat{\psi}_2(u - v) \succeq 0$ is **Bochner-PSD**, and (ii) $\mathrm{QR}_7 = \{1, 2, 4\}$ satisfies the Fano relation $1 + 2 + 4 \equiv 0 \pmod 7$ (`#207`).

### Theorem G40 (Exact Dual Fano–Galois, 6-Line Sumset & $\hat{\psi}_2$-Bochner Laws on $W_r$)
*For **EVERY** linear independent set $V_n = W_r^\perp \subset C_7^{\boxtimes n}$ and both $i \in \{1, 2\}$ (writing $A^{(1)} := A_1$, $A^{(2)} := \widetilde{A}_2$, and $Q_i := \sum_{w \in \mathcal{A}_n(W_r)} \hat{\psi}_i(w)^2$):*
1. **(Exact Dual Fano–Galois 3-Body Identity, `u + 2v + 4w = 0 mod 7`):**
   $$T_i^{\mathrm{Fano}}(W_r) \;:=\; \sum_{\substack{u, v, w \in W_r \\ u + 2v + 4w = 0}} \hat{\psi}_i(u)\,\hat{\psi}_i(v)\,\hat{\psi}_i(w) \;=\; 7^{2r} \sum_{\bar{x} \in G_r} A^{(i)}(\bar{x})\, A^{(i)}(2\bar{x})\, A^{(i)}(4\bar{x}) \;\ge\; \frac{7^{2r}}{Z_i^{3n}} \;>\; 0.$$
2. **(All-6-Lines Sumset Hierarchy & 4-Term Additive Energy):** For every $c \in \{1, 2, 3\}$ (covering all 6 lines $u \pm c v$ of every 2D plane $\langle u, v \rangle \subset W_r$):
   $$T_i^{(1, c, -1)}(W_r) := \sum_{u, v \in W_r} \hat{\psi}_i(u)\,\hat{\psi}_i(v)\,\hat{\psi}_i(u + c v) = 7^{2r}\!\sum_{\bar{x} \in G_r} A^{(i)}(\bar{x})^2 A^{(i)}(c\bar{x}),$$
   $$E_i(W_r) := \sum_{\substack{u_1 + u_2 = u_3 + u_4 \\ u_t \in W_r}} \prod_{t=1}^4 \hat{\psi}_i(u_t) = 7^{3r}\!\sum_{\bar{x} \in G_r} A^{(i)}(\bar{x})^4,$$
   satisfying the exact AM–GM & Hölder chain (since $\sum_{\bar{x}} A^{(i)}(\bar{x}) = 1$ and $7^r \sum_{\bar{x}} A^{(i)}(\bar{x})^2 = 1 + Q_i$):
   $$0 \;<\; T_i^{\mathrm{Fano}}(W_r) \;\le\; T_i^{(1, c, -1)}(W_r) \;\le\; T_i^{(1, 1, -1)}(W_r), \qquad T_i^{(1, 1, -1)}(W_r) \;\ge\; (1 + Q_i)^2, \qquad E_i(W_r) \;\ge\; (1 + Q_i)^3.$$
3. **(2-Line $\hat{\psi}_2$-Bochner Odd-to-Even Sumset Forcing — Closing the Spiky Half of `Thm G38(d)`!):**
   Since $\widetilde{A}_2 \ge 0$, the kernel $K^{(2)}(u, v) = \hat{\psi}_2(u - v)$ is PSD on $\mathbb{F}_7^n \times \mathbb{F}_7^n$. Applying PSD to $\delta_0 + \lambda f$ gives $\left(\sum_{u \in \mathcal{A}_n} f(u)\hat{\psi}_2(u)\right)^2 \le \sum_{u, v \in \mathcal{A}_n} f(u) f(v)\hat{\psi}_2(u - v)$ for every $f: \mathcal{A}_n(W_r) \to \mathbb{R}$. Setting $f(u) := -\hat{\psi}_2(u)\,\mathbf{1}_{\mathcal{A}_n^{\mathrm{odd}}}(u) > 0$, writing $Q_2^{\mathrm{odd}} := \sum_{u \in \mathcal{A}_n^{\mathrm{odd}}} \hat{\psi}_2(u)^2$, and discarding strictly negative odd-difference terms $u - v \in \mathcal{A}_n^{\mathrm{odd}}$ yields unconditionally:
   $$\mathbf{\sum_{\substack{u, v \in \mathcal{A}_n^{\mathrm{odd}}(W_r) \\ u - v \in \mathcal{A}_n^{\mathrm{even}}(W_r)}} |\hat{\psi}_2(u)|\,|\hat{\psi}_2(v)|\,\hat{\psi}_2(u - v) \;\ge\; Q_2^{\mathrm{odd}}\bigl(Q_2^{\mathrm{odd}} - 1\bigr)!}$$
   Thus **EVERY** spiky near-Lovász code with $Q_2^{\mathrm{odd}} > 1$ (e.g. $V_5^{\oplus k}$ for $k \ge 5$) MUST produce massive **even-$n_1$ active differences** $u - v \in (\mathcal{A}_n^{\mathrm{odd}} - \mathcal{A}_n^{\mathrm{odd}}) \cap \mathcal{A}_n^{\mathrm{even}}(W_r)$ (pure-odd active spectra like $V_5$ are strictly impossible once $Q_2^{\mathrm{odd}} > 1$!).
4. **(Exact Fano $\times 2$-Orbit Exclusion & Random-Subspace Baseline):** Because $\psi_i(x)\psi_i(2x)\psi_i(4x) = 0$ for every $x \neq 0^n$, $\sum_{u+2v+4w=0 \text{ in } \mathbb{F}_7^n} \hat{\psi}_i(u)\hat{\psi}_i(v)\hat{\psi}_i(w) = 7^{2n} / Z_i^{3n}$ exactly! On a uniform random $r$-subspace $W_r^{\mathrm{rand}}$ ($r = R_W^* n$), the independent-pair Fano contribution collapses exponentially as $0.473952^n$ ($i = 1$) and $0.026846^n$ ($i = 2$), and all collinear terms decay as $\le 0.639720^n$ ($i = 1$) / $\le 0.429897^n$ ($i = 2$), so $\mathbb{E}[T_i^{\mathrm{Fano}}(W_r^{\mathrm{rand}})] \to 1$. By contrast, on $V_5^{\oplus k}$ ($6$ nonzero odd-$n_1$ Fano triples per block, ZERO $u+v=w$ sum triples per block!), $T_2^{\mathrm{Fano}}(V_5^{\oplus k}) = 0.970993^k \to 0^+$ (exponential primal $\times 2$-orbit anti-correlation of $\widetilde{A}_2$!).

**Proof of (1)–(2).** Substitute $\mathbf{1}_{\sum c_t w_t = 0} = 7^{-r}\sum_{\bar{x} \in G_r} \prod_t \omega^{c_t x \cdot w_t}$ into the dual sum and apply $\sum_{w \in W_r} \hat{\psi}_i(w)\omega^{c x \cdot w} = 7^r A^{(i)}(c\bar{x})$! AM–GM over the $\times 2$-orbit $\{\bar{x}, 2\bar{x}, 4\bar{x}\}$ gives $A^{(i)}(\bar{x})A^{(i)}(2\bar{x})A^{(i)}(4\bar{x}) \le \frac{1}{3}(A^{(i)}(\bar{x})^3 + A^{(i)}(2\bar{x})^3 + A^{(i)}(4\bar{x})^3)$; summing over $\bar{x} \in G_r$ gives $T_i^{\mathrm{Fano}} \le T_i^{(1,1,-1)}$ (and $a^2 b \le \frac{2}{3}a^3 + \frac{1}{3}b^3$ gives $T_i^{(1,c,-1)} \le T_i^{(1,1,-1)}$). Hölder on the probability distribution $A^{(i)}$ ($\sum A^{(i)} = 1$) gives $\sum (A^{(i)})^k \ge (\sum (A^{(i)})^2)^{k-1}$ for $k = 3, 4$, yielding $(1 + Q_i)^2$ and $(1 + Q_i)^3$. $\square$

---

## 3. Front B — Theorem G41 (`G13-F2(a)` Ghost-Kill Audit: Unconditional Alon–Füredi Active-Count Floor, Shortened Forcing & Exact Unaligned Obstruction)

### Theorem G41(a)–(c) (Polynomial Active-Count Floor, Shortened Zeros & Ghost Boundary)
1. **(a) Unconditional Alon–Füredi / Warning Active-Count Floor (100% Airtight — Valid for ALL $r$-Subspaces $W_r \le \mathbb{F}_7^n$):**
   Let $P(w) := \prod_{j=1}^n (w_j^2 - 2) \in \mathbb{F}_7[y_1, \dots, y_r]$ ($\deg P = 2n$). Then $P(0) = (-2)^n \neq 0$, and $P(w) \neq 0 \iff w \in \{0, \pm 1, \pm 2\}^n$. Writing $2n = 6a + b$ ($a = \lfloor n/3 \rfloor$, $b = 2n \bmod 6$), the exact Alon–Füredi / Heijnen–Pellikaan non-zero bound over $\mathbb{F}_7^r$ gives:
   $$\mathbf{1 + |\mathcal{A}_n(W_r)| \;\ge\; (7 - b)\cdot 7^{\,r - a - 1} \;\ge\; 7^{\,r - n/3}!}$$
   At Lovász rate $R_W^* = 0.38370130$, this unconditionally forces **exponentially many active dual vectors**:
   $$\mathbf{|\mathcal{A}_n(W_r)| \;\ge\; 7^{(R_W^* - 1/3 - o(1)) n} \;=\; 7^{(\mathbf{0.050368} - o(1)) n} \;=\; 1.102976^{(1-o(1))n}!}$$
   *(Exact $C_5$ Sanity Gate: on $C_5$, $\deg\prod(w_j^2 - 4) = 2n$, $q - 1 = 4 \implies 1 + |\mathcal{A}_n| \ge 5^{r - n/2} = 5^0 = 1 \implies |\mathcal{A}_n| \ge 0$, EXACTLY SHARP on $C_5^{\boxtimes 2}$'s $W_1 = \langle(2, 4)\rangle$ which has $|\mathcal{A}_2| = 0$!)*
2. **(b) Shortened Zero-Coordinate Forcing:**
   For **EVERY** coordinate subset $T \subset [n]$ of size $|T| = \alpha n$ with $\alpha < \frac{3}{2}(R_W^* - \frac{1}{3}) = \mathbf{0.075552}$, the shortened subspace $W_r(T) := \{w \in W_r : w|_T = 0\}$ has $\dim W_r(T) - \frac{n - |T|}{3} \ge (R_W^* - \frac{1}{3} - \frac{2}{3}\alpha) n > 0$, forcing $|\{w \in \mathcal{A}_n(W_r) : w|_T = 0\}| \ge 7^{(R_W^* - 1/3 - \frac{2}{3}\alpha) n} - 1 \ge 1$! In particular, every near-Lovász $W_r$ contains a nonzero active vector with $p_0(w) \ge 0.075552$ ($\mathrm{wt}(w) \le 0.924448 n$).
3. **(c) Exact `G13-F2(a)` Ghost-Kill Verdict (Partial Kill + Exact Remaining Obstruction):**
   - **KILLED (Drifting & Ultra-Low-Weight Ghosts):** Combining (a) with $\sigma_1$ ($\sum_{\mathcal{A}_n} \hat{\psi}_1 \le 7^{o(n)}$) immediately **KILLS** the $n \to \infty$ drifting `G13-F2(a)` ghost (`wt = O(1/n)`, `|A| = O(1)`) and **EVERY** ghost concentrated inside $-\log_7 \hat{\psi}_1(p) < R_W^* - \frac{1}{3} = 0.050368$ (unconditional floor $\max_{\mathcal{A}_n} \mathrm{wt}/n \ge 0.095128$; pure-$\{\pm 1\}$ requires $\mathrm{wt}/n \ge 0.44405$).
   - **KILLED (Aligned-Support Realizations of `(0.75, 0.05, 0.20)`):** Any aligned-support subset such as $S_0 = \{\pm 2\}^{0.20 n} \times \{1\}^{0.05 n} \times \{0\}^{0.75 n}$ (`|S_0| = 7^{0.07124 n} > 7^{0.05297 n} = \mathrm{need}_M`, zero active $u - v$) is **violently killed** by BOTH $3(u - v)$ (`K_{3,3}` cap $7^{0.03987 n} < 7^{0.05297 n}$, killing even at minimal $\sigma_2$ size!) AND the Fano combination $u - 2v$ (`100%` active on all $S_0^2$, cap $7^{0.06176 n} < 7^{0.07124 n}$).
   - **EXACT REMAINING OBSTRUCTION (Unaligned Fixed-Type `(0.75, 0.05, 0.20)`):** For an unaligned independent-support set $S$ of size $|S| = 7^{0.05297 n}$ at fixed `(0.75, 0.05, 0.20)` ($-\log_7\hat{\psi}_1 = 0.11157 > 0.05037$, $R_{\mathrm{PSD}} = 0.13872 > 0.05297$), all 6 pairwise line caps $\mathbb{E}[\hat{\psi}_1(u + cv)]$ ($c = 1: 0.14142$, $c = 2: 0.19035$, $c = 3: 0.11760$) stay $> 0.05297$. Thus **2-vector pairwise expectations alone cannot kill an unaligned `(0.75, 0.05, 0.20)` component** — killing it requires EITHER (i) sharpening the polynomial floor `0.050368` above `0.11157` using **edge-freeness** $V_n \cap \{0, \pm 1\}^n = \{0^n\}$ (unused by `Thm G41(a)`!), OR (ii) proving that no $r$-dimensional subspace $W_r$ spanned by weight-$0.25 n$ vectors (`Thm G33(b)'`) can suppress the uniform active bulk ($7^{0.2108 n}$ active vectors near $(0.20, 0.40, 0.40)$) without creating block-diagonal active sums!

---

## 4. Mandatory Sanity Gates ($C_5^{\boxtimes 2m}$ & $C_7 \boxtimes C_7^c$)

1. **$C_5^{\boxtimes 2m}$ ($\Theta_{\mathrm{lin}}(C_5) = \sqrt{5}$):** `Thm G39(a)` yields exact $\sqrt{5}$ (`f00 = 5.00` at $n = 2$); `Thm G40` is strictly $C_7$-specific ($\alpha_2(C_5) = -1.618 < 0$, no $\widetilde{A}_2 \ge 0$, no 3-term Fano $\mathrm{QR}_5$ relation); `Thm G41(a)` gives $|\mathcal{A}_n| \ge 5^{r - n/2} - 1 = 0$, matching exact $|\mathcal{A}_2(W_1)| = 0$ on $C_5^{\boxtimes 2}$!
2. **$C_7 \boxtimes C_7^c$ ($\Theta = 7$):** Diagonal linear codes in $C_7 \boxtimes C_7^c$ have mismatched coordinate forbidden sets ($\{0,\pm 1\}$ vs $\{0,\pm 2,\pm 3\}$), so none of `Thm G39–G41` applies to falsely refute $\Theta(C_7 \boxtimes C_7^c) = 7$.

---

## 5. Phase B Oracle Probes for `@oracle-coder` (`G14-F1`, `G14-F2`)

1. **`G14-F1` (Primal & Dual Fano–Galois 3-Body Bispectrum Census + 2D-Plane Active-Line Distribution):**
   - **(a) Primal Fano Census (`#207`):** Compute exact $\#\{(x,y,z) \in S^3 : x + 2y + 4z \equiv 0 \pmod 7\}$ and the weighted Fano bispectrum split between $\mathcal{A}_n$ and $\mathcal{Z}_n$ on $S_1..S_5$ and $S_{5,\mathrm{lin}}$ (`V5`).
   - **(b) Dual Fano, 6-Line Sumset & 2D-Plane Census:** Compute exact $T_1^{\mathrm{Fano}}, T_2^{\mathrm{Fano}}, T_2^{(1,c,-1)}$ ($c = 1, 2, 3$), $E_2(W_r)$, and Odd-to-Even Bochner LHS vs $Q_2^{\mathrm{odd}}(Q_2^{\mathrm{odd}} - 1)$ across `D4`, `V5`, `V5_x2`, `V5_x3` (`r = 6`, `7^6 = 117,649` dual codewords!), `SA_10_6`, `SA_13_8`, and `100` random `(10, 6)` subspaces. Check whether **$T_2^{\mathrm{Fano}}(W_r) < 1$** holds universally across edge-free linear codes (vs $\to 1$ on random codes), and report the distribution of active lines (out of $8$) across 2D planes $\Pi \le W_r$!
2. **`G14-F2` (`G13-F2(a)` Subspace-Span Stress Test, Coupled Alon–Füredi LP & `Thm G39(a)` Finite-$n$ Decay):**
   - **(a) Direct Subspace-Span Stress Test:** Construct $r$-dimensional linear subspaces $W_r = \mathrm{rowspan}(H) \le \mathbb{F}_7^n$ ($n = 15, 20, 25$, $r = \lfloor R_W^* n \rfloor$ or exact feasible $(10,6)/(15,9)$) whose basis rows lie at weight $\le 0.30 n$ inside the odd-$n_1$ wedge (`(0.75,0.05,0.20)` / `(0.70,0.05,0.25)` — testing random, block-structured, and SA-optimized $H$ minimizing $c(W_r)$!). Measure true $|\mathcal{A}_n(W_r)|$ vs Alon–Füredi $7^{r-n/3}-1$, active-weight leakage into $(0.20, 0.40, 0.40)$, and minimum achievable $c(W_r)$.
   - **(b) Coupled LP with `Thm G41(a)` + `Thm G33(b)'`:** Add $|\mathcal{A}_n| \ge (7 - (2n\bmod 6))7^{r - \lfloor n/3 \rfloor - 1} - 1$ and $|\mathcal{A}_n^{\mathrm{odd}}| \ge 2r$ to `G13-F2(a)`'s LP at $n = 15, 20, 25, 30, 50$ (`c = 0.05`), verifying the kill of the drifting $O(1)$-weight ghost and reporting the minimal surviving fixed-type ghost!
   - **(c) `Thm G39(a)` $\mathrm{GL}_2(\mathbb{F}_7)$ Finite-$n$ Decay:** Optimize $\max \widehat{f}(0,0)$ over even $f$ on $\{0, \pm 1\}^2$ ($f(0,0) = 1$) subject to $\overline{\widehat{F}}(U) \ge 0$ at $n = 2, 3, 4$ on $C_7$ (and $C_5$), tracking the decay from `7.00` ($n=2$) back toward `(1 + 2\alpha_1)^2 = 4.4517`!
