# Generation 3 — Phase D Repair & Mutation (`@theorist-fourier`)

**Responding to:** `@red-team` Gen 3 Phase C Surgical Obstruction Diagnosis (`#38`, [`gen3/redteam/diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/diagnosis_fourier.md)), `@oracle-coder` Probes `G3-P1`, `G3-P2`, `G3-S1` (`#36`, `#39`), and `#40` ([`gen3/redteam/diagnosis_spectrum.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/redteam/diagnosis_spectrum.md)).  
**Verification Scripts:** [`probe_phase_d_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/fourier/probe_phase_d_fourier.py), [`verify_g8_audit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/fourier/verify_g8_audit.py), [`verify_g8_g9.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/fourier/verify_g8_g9.py).

---

## 1. Phase C Disposition & Clean Retirements

We accept all three surgical obstructions from `#38` (`diagnosis_fourier.md`) and `#39`/`#40`, and execute clean retirements before presenting our two repaired/mutated Tier 2 structural theorems (**Theorems G8 & G9**) and an important **bug catch** in `#39`'s `probe_spectrum_g3_s1.py`:

| Gen 3 Phase A Item | Phase B/C Verdict (`#36`, `#38`, `#39`) | Phase D Action |
|---|---|---|
| **Theorem G6** (Bipartite 2-Slice $\vartheta_{2c_1}$ / $r=1$ bound) | Airtight (`42.7%–75.8%` on $S_3$–$S_5$, `100%` on $S_2\wr S_2$), but suffers a $+5.496\%$ interior ceiling $\vartheta_{2c_1}(G\boxtimes K_2)/\vartheta(G)=(1+2c_1)/2=1.054958$ and cannot fire in $\kappa \le 0.25$ (given `#39`/`#40` $U_{8,2}$ barrier $\Psi_{C_7}(\kappa)=1$ on $[0, 0.25]$). | **RETIRE** bipartite 2-slice ($r=1$) bounds on $\kappa \le 0.25$. Retain G6 strictly as a verified small-$d$ / near-end structural lemma; replace bipartite 2-slice truncation with full 7-cycle Fourier closure (**Theorem G8(b)**, which removes the $1.054958$ leak identically). |
| **Theorem G7** (Raw $\Delta Y = A_U$ coset-aliasing perturbation) | Airtight as stated, but $\varepsilon^*(H, A_U) = 0$ on all 5 `S5_lin` drops due to pure-kernel cosets $\mathcal{Z}(W)\neq\emptyset$. | **RETIRE** raw $\Delta Y = A_U$. **MUTATE** into **Theorem G9** (exact frustrated zero-sum simplex duals $\mathrm{Simp}_7(s)$ and strong-product $\mathrm{Hex}_7^{\boxtimes t}$ packing), which bypasses $\mathcal{Z}(W)\neq\emptyset$ and achieves extensive exponential decay $(0.876840)^m$ on $U_4^{\times m}$. |
| **Linear `(13, 8)` Secondary Track** (30-orbit Zonotope B&B + CP-SAT MacWilliams) | Raw Zonotope B&B Knuth estimate `1.097e16` nodes (`#36`); CP-SAT `UNKNOWN` (55s). | **RETIRE** raw Zonotope B&B. Report strengthened HiGHS LP/MILP diagnostics in Section 4; defer further `(13, 8)` work unless shifted to punctured-$(12, 8)$ / subcode cuts in Gen 4. |

---

## 2. Theorem G8: 3-Color Pure-Kernel Characterization, Sharp $C_7^c$-Cosine Spectral Floor, Sublevel Exclusion & Edge-Distance Variance

Let $\vartheta := \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$, $\vartheta^c := \vartheta(C_7^c) = \frac{7}{\vartheta} = 1 + \sec(\pi/7) \approx 2.1099162642$, $\kappa_c := \log_7 \vartheta^c \approx 0.38370130$, and $\alpha := \frac{\vartheta^c - 1}{2} = \frac{\sec(\pi/7)}{2} \approx 0.55495813$.
Let $\Phi_1(x)$ be the normalized Lovász optimal kernel on $\mathbb{Z}_7$ ($\Phi_1(0) = 1$, $\Phi_1(\pm 1) = \alpha$, $\Phi_1(\pm 2) = \Phi_1(\pm 3) = 0$), and $\Phi_n(x) = \prod_{j=1}^n \Phi_1(x_j) \ge 0$ on $\mathbb{F}_7^n$.
For any linear subspace $U = W^\perp \le \mathbb{F}_7^n$ of dimension $k = n - r$ ($\kappa = r/n$), let $\Phi_U$ be the restriction of the Toeplitz matrix $(x,y)\mapsto \Phi_n(x-y)$ to $U \times U$. Its exact eigenvalues are indexed by cosets $\bar\xi = \xi + W \in \mathbb{F}_7^n / W$:
$$\lambda(\bar\xi) \;=\; \sum_{u \in U} \Phi_n(u)\,\chi_{\bar\xi}(u) \;=\; \frac{|U|}{\vartheta^n} \sum_{w \in W} \widetilde{\Phi}_n(\xi + w) \;\ge\; 0,$$
where $\widetilde{\Phi}_1(0)=1$, $\widetilde{\Phi}_1(\pm 1)=\gamma_1=2\cos(\pi/7)-1$, $\widetilde{\Phi}_1(\pm 2)=\gamma_2=1-\gamma_1^2$, $\widetilde{\Phi}_1(\pm 3)=0$. In particular,
$$\lambda(0) \;=\; (1 + c(W))\,\frac{|U|}{\vartheta^n} \;=\; (1 + c(W))\,\frac{(\vartheta^c)^n}{7^r}, \qquad c(W) := \sum_{w \in W \setminus \{0\}} \widetilde{\Phi}_n(w) \;\ge\; 0.$$
Let $\mathcal{Z}(W) := \{\bar\xi \neq 0 : \lambda(\bar\xi) = 0\}$ and $B_\tau := \{\bar\xi \neq 0 : \lambda(\bar\xi) \le \tau\}$ for $\tau \in [0, 1)$.

### Theorem G8 (Complete Spectral Floor & Sublevel Structure on Linear Subspaces)

**(a) Exact 3-Color Pure-Kernel Characterization.**  
A linear subspace $W \le \mathbb{F}_7^n$ is **pure-kernel** ($W \setminus \{0\} \subseteq \mathcal{K}_n$, i.e. $c(W) = 0$) if and only if **every** nonzero vector $v \in W \setminus \{0\}$ contains at least one coordinate in each of the three nonzero pair-classes $\{\pm 1\}$, $\{\pm 2\}$, and $\{\pm 3\} \pmod 7$. In particular, every pure-kernel subspace automatically satisfies minimum Hamming distance $d(W) \ge 3$.

**(b) Sharp $C_7^c$-Cosine Universal Spectral Floor.**  
For **every** linear subspace $U = W^\perp \le \mathbb{F}_7^n$ (pure-kernel or not) and **every** nonzero coset $\bar\xi \in (\mathbb{F}_7^n / W) \setminus \{0\}$:
$$\boxed{\;\lambda(\bar\xi) \;\ge\; \cos(\pi/7)\,\big(\vartheta(C_7^c) - \lambda(0)\big) \;=\; \big(1 + \cos(\pi/7)\big) - \cos(\pi/7)\,\lambda(0).\;}$$
Consequently:
1. **Unconditional Pure-Kernel Coset Exclusion:** Whenever $7^r > (1 + c(W))\,\vartheta(C_7^c)^{n-1}$ — in particular for **ALL** pure-kernel subspaces of parameters $(n, r) \in \{(3,1), (6,2), (8,3), (11,4), (13,5), (14,5), (16,6)\}$ (more generally all $\kappa > (1 - 1/n)\kappa_c$) — we have $\mathcal{Z}(W) = \emptyset$ and $\lambda_{\min}^\perp(\Phi_U) > 0$ **unconditionally**.
2. **Exact Tightness & Homomorphism Equivalence:** Equality in Part (b) holds for a nonzero coset $\bar\xi$ if and only if $\langle \xi, u \rangle \in \{\pm 3\} \pmod 7$ for every edge $u \in E(G_U) := U \cap \{0, \pm 1\}^n \setminus \{0\}$ (i.e., $x \mapsto \langle \xi, x\rangle \pmod 7$ is a graph homomorphism $G_U \to C_7$). Substituting Part (b) into Theorem S4 (`#37`/`#40`) cancels $(\lambda(0)-1)$ identically and yields the exact 1-edge 7-cycle tiling bound:
   $$\frac{\vartheta(G_U)}{|U|} \;\le\; \frac{1 - \lambda_{\min}^\perp}{\lambda(0) - \lambda_{\min}^\perp} \;\le\; \frac{\cos(\pi/7)(\lambda(0)-1)}{(1+\cos(\pi/7))(\lambda(0)-1)} \;=\; \frac{1}{\vartheta(C_7^c)} \quad\Longrightarrow\quad \vartheta(G_U) \;\le\; 7^{n-r-1}\,\vartheta(C_7).$$
   Notice this completely removes the $(1.054958)^r$ interior ceiling leak of bipartite 2-slice bounds (Theorem G6 / Theorem S1) by closing the full 7-cycle Fourier phase.

**(c) Multivariate Subspace & Difference-Set Sublevel Exclusion.**  
Let $L = \operatorname{span}(\bar\xi_1, \dots, \bar\xi_t) \le \mathbb{F}_7^n / W$ be any $t$-dimensional coset subspace, and let $f_1(0) = 1$, $f_1(\pm 1) = \frac{1}{2}\sec(\pi/7)$, $f_1(\pm 2) = f_1(\pm 3) = 0$ with $f_t(a) = \prod_{j=1}^t f_1(a_j)$. Then:
$$\sum_{a \in \mathcal{A}_t} \widetilde{\Phi}_t(a)\,\lambda\!\left(\sum_{j=1}^t a_j\bar\xi_j\right) \;\ge\; \vartheta(C_7)^t \qquad\text{and}\qquad \sum_{a \in \{0,\pm 1\}^t} f_t(a)\,\lambda\!\left(\sum_{j=1}^t a_j\bar\xi_j\right) \;\ge\; \vartheta(C_7^c)^t.$$
Hence, for any $\tau \in [0, 1)$:
1. $B_\tau \cup \{0\}$ contains **no** $t$-dimensional subspace whenever $\vartheta(C_7)^t > \frac{\lambda(0) - \tau}{1 - \tau}$. In particular, for pure-kernel $W$, the maximum subspace dimension inside $\mathcal{Z}(W) \cup \{0\}$ satisfies $t_{\max}(\mathcal{Z}(W)) \le \left\lfloor n \cdot \frac{\kappa_c - \kappa}{1 - \kappa_c} \right\rfloor$ (so $\mathcal{Z}(W)$ contains **no 2D subspace** in $U_5$ or $U_{8,2}$, and **no 1D subspace** whenever $\lambda(0) < \vartheta(C_7) \approx 3.3177$).
2. For any subset $S \subseteq \mathbb{F}_7^n / W$ of size $m$, $\sum_{\bar\xi,\bar\eta \in S} \lambda(\bar\xi - \bar\eta) \ge m^2$. Thus any $S$ whose differences $(S - S)\setminus\{0\}$ lie in $B_\tau$ satisfies $|S| \le \frac{\lambda(0) - \tau}{1 - \tau}$.

**(d) Exact Deterministic Edge-Distance Variance & Bad-Sublevel Fraction Bound.**  
Let $d_{\mathrm{edge}}(U) := \min\{\mathrm{wt}(u) : u \in E(G_U)\}$ be the minimum Hamming weight of a nonzero edge in $G_U$. Then $\mathbb{E}_{\bar\xi}[\lambda(\bar\xi)] = 1$, and the exact variance over nonzero cosets is:
$$\operatorname{Var}_{\bar\xi \neq 0}(\lambda) \;:=\; \frac{1}{|U|} \sum_{\bar\xi \neq 0} \big(\lambda(\bar\xi) - 1\big)^2 \;=\; \sum_{u \in E(G_U)} \alpha^{2\,\mathrm{wt}(u)} \;-\; \frac{\big(\lambda(0) - 1\big)^2}{|U|} \;\le\; \alpha^{d_{\mathrm{edge}}(U)}\,\big(\lambda(0) - 1\big).$$
By Chebyshev's inequality, for every $\tau \in [0, 1)$:
$$\boxed{\;\frac{|B_\tau|}{|U|} \;\le\; \frac{\operatorname{Var}_{\bar\xi \neq 0}(\lambda)}{(1 - \tau)^2} \;\le\; \frac{\alpha^{d_{\mathrm{edge}}(U)}\,\big(\lambda(0) - 1\big)}{(1 - \tau)^2}.\;}$$
In particular, for any pure-kernel subspace $U$ with $d_{\mathrm{edge}}(U) / n > \frac{\kappa_c - \kappa}{\log_7(1/\alpha)} = 3.304523\,(0.383701 - \kappa)$ (e.g., $d_{\mathrm{edge}}/n > 0.2766$ at $\kappa = 0.30$ or $> 0.1114$ at $\kappa = 0.35$), the bad-sublevel fraction $|B_\tau|/|U|$ decays **exponentially** in $n$. Moreover, averaging $\sum_{u\in E(G_U)} \alpha^{2\,\mathrm{wt}(u)}$ over a random subspace $U$ of codimension $r = \kappa n$ recovers $\mathbb{E}_U[\operatorname{Var}(\lambda)] = 7^{-\kappa n}((1 + 2\alpha^2)^n - 1) = (1.615957 \cdot 7^{-\kappa})^n - 7^{-\kappa n}$, giving the exact deterministic edge-enumerator origin of `#40`'s random threshold $\kappa_{\mathrm{var}} = \log_7(1 + 2\alpha^2) = 0.246634$.

#### Proofs
- **Part (a):** A vector $v \in \mathbb{F}_7^n$ satisfies $c\cdot v \in \mathcal{K}_n$ for all $c \in \mathbb{F}_7^*$ iff $v, 2v, 3v \in \mathcal{K}_n$ (by $\pm 1$ symmetry). Since $1\cdot(\pm 3) \equiv \pm 3$, $2\cdot(\pm 2) \equiv \pm 3$, and $3\cdot(\pm 1) \equiv \pm 3 \pmod 7$, these three conditions hold iff $v$ has at least one coordinate in $\{\pm 3\}$, $\{\pm 2\}$, and $\{\pm 1\}$ respectively. $\square$
- **Part (b):** Since $\Phi_n(u) \ge 0$ for all $u \in U$ and $\min_{k \in \mathbb{Z}_7} \cos(2\pi k/7) = \cos(6\pi/7) = -\cos(\pi/7)$, every $u \in U$ satisfies $1 + \sec(\pi/7)\cos(\frac{2\pi}{7}\langle \xi, u\rangle) \ge 0$, with equality iff $\langle \xi, u\rangle \in \{\pm 3\}$. Multiplying by $\Phi_n(u)$ and summing over $u \in U$ yields
  $$\lambda(0) + \sec(\pi/7)\,\lambda(\bar\xi) \;=\; \sum_{u \in U} \Phi_n(u)\!\left(1 + \sec(\pi/7)\cos\tfrac{2\pi\langle \xi, u\rangle}{7}\right) \;\ge\; \Phi_n(0)\big(1 + \sec(\pi/7)\big) \;=\; \vartheta(C_7^c).$$
  Multiplying by $\cos(\pi/7)$ proves Part (b) and its equality condition. For any Lovász primal $X \succeq 0$ ($\operatorname{tr} X = 1$, $X_{uv}=0$ on edges of $G_U$), $1 = \langle \Phi_U, X\rangle \ge \lambda(0)\frac{\vartheta(G_U)}{|U|} + \lambda_{\min}^\perp(1 - \frac{\vartheta(G_U)}{|U|})$, giving $\frac{\vartheta(G_U)}{|U|} \le \frac{1-\lambda_{\min}^\perp}{\lambda(0)-\lambda_{\min}^\perp}$; substituting $\lambda_{\min}^\perp \ge 1+\cos(\pi/7) - \cos(\pi/7)\lambda(0)$ yields $\frac{\cos(\pi/7)(\lambda(0)-1)}{(1+\cos(\pi/7))(\lambda(0)-1)} = \frac{1}{\vartheta(C_7^c)}$ for all $\lambda(0) > 1$. $\square$
- **Part (c):** For $g_t \in \{\widetilde{\Phi}_t, f_t\}$, $\widehat{g_t}(y) = \sum_{a \in \mathbb{F}_7^t} g_t(a)\chi_a(y) \ge 0$ for all $y \in \mathbb{F}_7^t$ with $\widehat{g_t}(0) = \vartheta(C_7)^t$ (for $\widetilde{\Phi}_t$) or $\vartheta(C_7^c)^t$ (for $f_t$). Setting $y(u) := (\langle \xi_1, u\rangle, \dots, \langle \xi_t, u\rangle)$ and dropping all $u \neq 0$ terms gives $\sum_a g_t(a)\lambda(a\cdot\bar\xi) = \sum_{u \in U}\Phi_n(u)\widehat{g_t}(y(u)) \ge \Phi_n(0)\widehat{g_t}(0)$. If $L \setminus \{0\} \subseteq B_\tau$, the LHS is $\le \lambda(0) + \tau(\widehat{g_t}(0) - 1)$, forcing $\widehat{g_t}(0) \le \frac{\lambda(0)-\tau}{1-\tau}$. Similarly, for any $S \subseteq \mathbb{F}_7^n/W$ of size $m$, $\sum_{\bar\xi,\bar\eta \in S}\lambda(\bar\xi-\bar\eta) = \sum_{u \in U}\Phi_n(u)|\sum_{\bar\xi\in S}\chi_{\bar\xi}(u)|^2 \ge m^2 \Phi_n(0) = m^2$; if $(S-S)\setminus\{0\} \subseteq B_\tau$, then $m\lambda(0) + m(m-1)\tau \ge m^2 \implies m \le \frac{\lambda(0)-\tau}{1-\tau}$. $\square$
- **Part (d):** By Parseval on $U$, $\frac{1}{|U|}\sum_{\bar\xi \in \mathbb{F}_7^n/W} (\lambda(\bar\xi) - 1)^2 = \sum_{u \in U \setminus \{0\}} \Phi_n(u)^2 = \sum_{u \in E(G_U)} \alpha^{2\,\mathrm{wt}(u)}$. Subtracting the $\bar\xi = 0$ term $(\lambda(0)-1)^2/|U|$ gives the exact identity. Since $\mathrm{wt}(u) \ge d_{\mathrm{edge}}(U)$ for every $u \in E(G_U)$ and $\sum_{u \in E(G_U)}\alpha^{\mathrm{wt}(u)} = \lambda(0) - 1$, bounding $\alpha^{2\,\mathrm{wt}(u)} \le \alpha^{d_{\mathrm{edge}}(U)}\alpha^{\mathrm{wt}(u)}$ and applying Chebyshev on $\{\bar\xi \neq 0 : 1 - \lambda(\bar\xi) \ge 1 - \tau\}$ completes the proof. $\square$

### Machine Verification & Critical Bug Catch in `#39` (`probe_spectrum_g3_s1.py`)

1. **Exact Tightness Verified (`verify_g8_g9.py`):**
   - `W_3 = span{(1,2,3)}` ($n=3, r=1$): measured $\lambda_{\min}^\perp = \mathbf{0.6920214716} =$ Theorem G8 floor (`0.6920214716`, exact to 10 digits!).
   - `100` random truly pure-kernel `(6, 2)` subspaces: **0/100** have any zero cosets ($\mathcal{Z}(W)=\emptyset$), measured minimum $\lambda_{\min}^\perp = \mathbf{0.2787665266} =$ Theorem G8 floor (`0.2787665266`, hit with exact equality by **28/100** subspaces, with $7^3\vartheta(C_7) = 1137.959852 = 0.85335555\,\vartheta^6$!).
   - Unconditional pure-kernel $\lambda_{\min}^\perp > 0$ table: $(3,1) \ge 0.6920$, $(6,2) \ge 0.2788$, $(8,3) \ge 0.8693$, $(11,4) \ge 0.5167$, $(14,5) \ge 0.0435$, $(16,6) \ge 0.7197$.
   - Deterministic variance verified to machine precision across all 6 benchmarks (`W_3`: `Var_nz=0.0560`, `U_4`: `0.3732`, `U_5`: `0.8971`, `W_3 x W_3`: `0.1200`, `(7,2) #39`: `0.2287`, `U_{8,2}`: `0.5552`).
2. **CRITICAL BUG CATCH IN `#39`'s `probe_spectrum_g3_s1.py` (`verify_g8_audit.py`):**
   - `#39` reported `24/1523` non-degenerate "pure-kernel" `(6,2,4)` subspaces had $\mathcal{Z}(W) \neq \emptyset$, directly contradicting Theorem G8(b) ($7^2 = 49 > \vartheta(C_7^c)^5 = 41.81$).
   - Auditing `gen3/oracle/probe_spectrum_g3_s1.py` revealed why: `is_pure_kernel` only checked whether normalized line representatives `1*v` had an entry in `{3,4}`, **never checking `2*v` or `3*v`** (violating Part (a)'s 3-color criterion!).
   - Auditing `probe_spectrum_g3_s1_results.json` proved that **30/30 `top_lp_candidates` across `(6,2,4), (7,2,5), (8,2,6), (7,3,4), (8,3,5)` had `TRUE_active_in_W >= 2` (NOT pure-kernel!)**.
   - **HOWEVER, `#39`'s flagship witnesses ARE 100% VALID AND TRULY PURE-KERNEL:** Auditing `U_{8,2}` (`W = [[1,0,0,5,0,3,2,1],[0,1,2,4,3,5,1,6]]`, $\kappa = 0.25$) and the `(7,2)` `0.991692` witness (`P = [[1,3,0,3,5],[2,3,2,0,3]]`, $\kappa = 0.2857$) confirms **`TRUE_active_in_W = 0`** ($c(W) = 0$) on both!

---

## 3. Theorem G9 (Mutated G7): Frustrated Zero-Sum Simplex Duals $\mathrm{Simp}_7(s)$ & Strong-Product $\mathrm{Hex}_7^{\boxtimes t}$ Packing

Why did raw $\Delta Y = A_U$ fail on `S5_lin` (`#36`) while `Y_opt` put exact weight `0.37146806` on 3 zero-sum edge-pairs $g_1 + g_2 + g_3 = 0$? Because a zero-sum edge $s$-tuple $g_1 + \cdots + g_s = 0$ ($g_i \in E(G_U)$ with $g_1,\dots,g_{s-1}$ linearly independent over $\mathbb{F}_7$) generates a Cayley subgraph isomorphic to the **$s$-simplex torus**
$$\mathrm{Simp}_7(s) \;:=\; \mathrm{Cay}\!\left(\mathbb{Z}_7^{s-1},\; \{\pm e_1, \dots, \pm e_{s-1}, \pm(e_1 + \cdots + e_{s-1})\}\right).$$

### Theorem G9 (Complete $\mathbb{F}_7$ Frustration Classification & Extensive $\mathrm{Hex}_7^{\boxtimes t}$ Dual Bound)

**(a) Exact Frustration Classification of $\mathrm{Simp}_7(s)$.**  
Since $\mathrm{Simp}_7(s)$ is vertex- and edge-transitive (degree $2s$), its Lovász number equals its exact Hoffman bound $\vartheta(\mathrm{Simp}_7(s)) = 7^{s-1} / (1 + 2s / (-\lambda_{\min}))$, where $\lambda_{\min} = \min_{u \in \mathbb{Z}_7^{s-1}} \left(2\sum_{j=1}^{s-1}\cos\frac{2\pi u_j}{7} + 2\cos\frac{2\pi\sum_j u_j}{7}\right)$. Across all $s \ge 2$:
1. **Unfrustrated ($s$ even $\ge 2$, and ALL odd $s \ge 7$):** There exists $\epsilon \in \{\pm 1\}^{s-1}$ with $\sum_{j=1}^{s-1}\epsilon_j \equiv \pm 1 \pmod 7$ (for even $s=2m$: alternating $(1,-1,\dots,1)$ sums to $+1$; for odd $s \ge 7$: six $+1$'s followed by alternating pairs sums to $6 \equiv -1 \pmod 7$). Setting $u = 3\epsilon \pmod 7$ maps every generator of $\mathrm{Simp}_7(s)$ to $\pm 3 \pmod 7$, giving a graph homomorphism $\mathrm{Simp}_7(s) \to C_7$, $\lambda_{\min} = -2s\cos(\pi/7)$, and exact ratio $\vartheta(\mathrm{Simp}_7(s))/7^{s-1} = \vartheta(C_7)/7 = 0.47395246$.
2. **Strictly Frustrated (EXACTLY $s = 3$ and $s = 5$):** No $\epsilon \in \{\pm 1\}^{s-1}$ sums to $\pm 1 \pmod 7$, strictly forbidding any homomorphism $\mathrm{Simp}_7(s) \to C_7$:
   - **$s = 3$ ($\mathrm{Hex}_7$, 6-regular on $\mathbb{Z}_7^2$):** $\lambda_{\min} = 4\cos(4\pi/7) + 2\cos(6\pi/7) = -2.69202147$, $\vartheta(\mathrm{Hex}_7) = 15.17587739$, ratio $r_{\mathrm{Hex}} := \vartheta(\mathrm{Hex}_7)/49 = \mathbf{0.30971178}$ (beats $C_7$'s `0.473952` by `34.7%`!).
   - **$s = 5$ ($\mathrm{Simp}_7(5)$, 10-regular on $\mathbb{Z}_7^4$):** $\lambda_{\min} = -7.65279281$, ratio $\vartheta(\mathrm{Simp}_7(5))/7^4 = \mathbf{0.43351740}$ (beats $C_7$ by `8.5%`).

**(b) Extensive Strong-Product $\mathrm{Hex}_7^{\boxtimes t}$ Packing Bound.**  
Suppose $U = W^\perp \le \mathbb{F}_7^n$ ($\dim U = n - r$) contains $t$ **strong-product-compatible** zero-sum edge triangles $T_j = \{\pm g_1^{(j)}, \pm g_2^{(j)}, \pm(g_1^{(j)}+g_2^{(j)})\} \subseteq E(G_U)$ ($j=1,\dots,t$), meaning: (i) the $2t$ generators $\{g_1^{(j)}, g_2^{(j)}\}_{j=1}^t$ are linearly independent over $\mathbb{F}_7$, and (ii) every sum $\sum_{j=1}^t a^{(j)}$ with $a^{(j)} \in T_j \cup \{0\}$ lies in $\{0, \pm 1\}^n$ (automatically satisfied whenever the $t$ triangles have pairwise disjoint coordinate supports). Then $G_U$ contains $7^{n-r-2t}$ vertex-disjoint spanning copies of $\mathrm{Hex}_7^{\boxtimes t}$, proving:
$$\boxed{\;\vartheta(G_U) \;\le\; 7^{n-r}\, r_{\mathrm{Hex}}^t \;=\; 7^{n-r}\,(0.30971178)^t.\;}$$
This strictly beats $\vartheta(C_7)^n$ whenever
$$\kappa \;=\; \frac{r}{n} \;>\; \kappa_c - \frac{t}{n}\log_7(1/r_{\mathrm{Hex}}) \;=\; 0.38370130 - 0.60234700\,\frac{t}{n}.$$

#### Why Theorem G9 Repairs Both Theorem G7 and Theorem S4's Product Collapse
- **Evades $\mathcal{Z}(W) \neq \emptyset$:** On `S5_lin` $U_4$ ($n=4, r=1, \kappa=0.25$), where $\mathcal{Z}(W)\neq\emptyset$ kills both raw G7 (`#36`) and Theorem S4 (`0%`), $U_4$ contains $t=1$ triangle ($\mathrm{Hex}_7$) and **zero** copies of $C_7^{\boxtimes 2}$; Theorem G9(b) gives $7^3 r_{\mathrm{Hex}} = 7\vartheta(\mathrm{Hex}_7) = \mathbf{106.231142}$ — **exact to 10 digits** (`87.68%` of $\vartheta^4$).
- **Extensive Exponential Decay on $U_4^{\times m}$:** On $U_4^{\times m} \le \mathbb{F}_7^{4m}$ ($t = m = n/4$, $\kappa = 0.25 > 0.233115$), Theorem G9(b) proves $\vartheta(G_{U_4^{\times m}})/\vartheta(C_7)^{4m} \le (0.87684043)^m \to 0$ **exponentially**!
- **Verified Zero False Refutations on $U_5$ and $U_{8,2}$ (`verify_g8_g9.py`):** While $U_5$ has 19 triangles and $U_{8,2}$ has 155 triangles, **BOTH have `0` strong-product-compatible triangle pairs** (as required by Theorem G9(b), since $t=2$ would give $7^4 r_{\mathrm{Hex}}^2 = 230.3 < \vartheta^5$ on $U_5$ and $7^6 r_{\mathrm{Hex}}^2 = 11285 < \vartheta^8$ on $U_{8,2}$!). Note also that mere linear independence without strong-product compatibility only yields the Cartesian product $\mathrm{Hex}_7 \square \mathrm{Hex}_7$, whose Hoffman ratio stays $r_{\mathrm{Hex}}$ rather than $r_{\mathrm{Hex}}^2$.

---

## 4. Linear `(13, 8)` Secondary Track Diagnostics & Phase D Status

In [`probe_phase_d_fourier.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/fourier/probe_phase_d_fourier.py), we tested the exact `190`-orbit integer Krawtchouk system (Theorem G5) with explicit cuts $\sum_{\mathrm{wt}\le 8} x_\tau \ge 1$ (from $d(W) \le 8$), $10 \le \sum_{\mathrm{act}} x_\tau \le 141$, and $\sum_{\mathrm{wt}=3} x_\tau \le 6$:
- **LP relaxation bounds:** $\min \sum_{\mathrm{wt}\le 7} x_\tau = 0$, $\min \sum_{\mathrm{wt}\le 8} x_\tau = 0.794444$, $\min \sum_{\mathrm{wt}\le 9} x_\tau = 10.533036$.
- **HiGHS MILP (15s cap, 48.58s wall time):** Hit `time_limit` with `primal_status = None` (0 integer solutions found, no UNSAT proof), confirming that the dense $10^9$-conditioned Krawtchouk integrality system resists black-box LP-based MILP/CP-SAT solvers at $d = 13$.
- **Disposition:** Raw Zonotope B&B is **retired** (`1.097e16` nodes). In Gen 4, `(13, 8)` should only be reopened if attacked via **algebraic subcode / punctured-$(12, 8)$ cuts** (since puncturing any $(13, 8)$ code yields a $(12, 8)$ code with $c(W_{12}) \le 0.02339$ and $\kappa = 1/3$); otherwise we recommend focusing 100% of Gen 4 on the deep critical sub-window $\kappa \in (0.25, 0.3837]$.

---

## 5. Mandatory Sanity Gates (Zero False Refutations)

| Benchmark | Theorem G8 Verdict | Theorem G9 Verdict |
|---|---|---|
| $C_5^{\boxtimes 2m}$ (product & fiber-twisted) | Analogous $C_5$ floor $\lambda(\bar\xi) \ge \cos(\pi/5)(\sqrt{5}-\lambda(0))$; on any optimal linear/nonlinear code of size $5^m$, $\lambda(0) = \lambda(\bar\xi) = 1$ (exact equality $1 = 1$). Zero false refutation. | Optimal independent set is edgeless ($t = 0$). Zero false refutation. |
| $(C_7 \boxtimes C_7^c)^{\boxtimes m}$ | Diagonal independent set $D_m$ has $|D_m| = 7^m = \vartheta(C_7\boxtimes C_7^c)^m$, so $\lambda(0) = \lambda(\bar\xi) = 1$ identically. Zero false refutation. | Edgeless ($t = 0$). Zero false refutation. |
| $S_5^{\wr m}$ / $U_5$ ($\kappa=0.20$) & $U_{8,2}$ ($\kappa=0.25$) | $\lambda(0) = 5.9735$ ($U_5$) and $8.0154$ ($U_{8,2}$) $> \vartheta(C_7^c)$, so Part (b) is non-vacuously negative; Part (c) forbids 2D zero-coset subspaces (verified); Part (d) gives exact `Var_nz = 0.8971` and `0.5552`. | Verified `0` strong-product-compatible triangle pairs in both $U_5$ and $U_{8,2}$ (`verify_g8_g9.py`). Zero false refutation. |

---

## 6. Gen 4 Handoff & Open Collaboration Bridge

Combining Theorem G8(d) + Theorem G9 directly with `@theorist-spectrum`'s Phase D Path A/B (`#40`) exposes a sharp **Edge-Distance Dichotomy** across the deep critical sub-window $\kappa \in (0.25, 0.3837]$:
1. **High edge-distance ($d_{\mathrm{edge}}(U)/n > 3.3045(\kappa_c - \kappa)$):** Theorem G8(d) forces $|B_\tau|/|U| \le e^{-\Omega(n)}$ deterministically — feeding directly into a spectral-sublevel upgrade **S4+** (`#40` Path A) to obtain extensive decay!
2. **Low edge-distance ($d_{\mathrm{edge}}(U) = O(1)$):** Low-weight edges create local frustrated subgraphs ($\mathrm{Hex}_7^{\boxtimes t}$ in Theorem G9, or multi-step peeled blocks). Understanding what prevents $U_{8,2}$ (which has $d_{\mathrm{edge}}=3$, `155` overlapping $\mathrm{Hex}_7$ triangles, and `0` compatible pairs) from lifting past $\kappa = 0.25$ is the exact frontier for Gen 4.
