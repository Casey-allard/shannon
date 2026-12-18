# Generation 19 Phase A — Track Wild Report

**Standalone Verifier:** [`verify_gen19_wild.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/wild/verify_gen19_wild.py) (**`2.93s`**, single-threaded, `2 GiB`, `-u -W error`, **exit `0`**, zero warnings, zero oracle imports).  
**Scope:** Strictly outside sealed `PRIOR_BARRIERS_INDEX.md` §§1–23 (`B1–B15`, `W25.3'`, `W26.1`–`W26.3`).

---

## 1. Route A — `Thm W27.1(a)–(d)`: Exact Symmetric Sinkhorn Asymptotic Bochner Law, Zero-Support Anti-Localization, Critical Puncturing Threshold $\beta^*(q)$, & Simultaneous Galois $\mathbb{F}_7^\times$-Closure

### Theorem W27.1(a) (Exact Primal–Dual Symmetric Sinkhorn Formula for $E_{\mathrm{fixed}}^{(\infty)}(q; c, 2)$)
For every type $q = (p_0, p_1, p_2, p_3) \in \Delta_3$ (with 1D marginal $\nu_q = (p_0, p_1/2, p_2/2, p_3/2, p_3/2, p_2/2, p_1/2)$ on $\mathbb{F}_7$) and every $c \in \{1, 2, 3\}$, let $(K_c)_{ab} := \widehat{\psi}_1(c(a - b)) \ge 0$. By exact Sanov large deviations on joint empirical types $P \in \mathcal{P}(\mathbb{F}_7^2)$ with $P_1 = P_2 = \nu_q$ (and $P_{ab} = 0$ on $K_{c, ab} = 0$) and Gibbs / symmetric matrix-scaling duality ($P^*_{ab} = u_a u_b (K_c)_{ab}$ solving $u_a \sum_b (K_c)_{ab} u_b = \nu_q(a)$):
$$E_{\mathrm{fixed}}^{(\infty)}(q; c, 2) \;=\; \min_{\substack{P \ge 0:\; P_1 = P_2 = \nu_q \\ P_{ab} = 0\text{ on } c(a-b)=\pm 3}} \Bigl[2 H_7(\nu_q) - H_7(P) - \sum_{a, b \in \mathbb{F}_7} P_{ab} \log_7 (K_c)_{ab}\Bigr] \;=\; 2 \sum_{a \in \mathbb{F}_7} \nu_q(a) \log_7 \frac{u_a}{\nu_q(a)}.$$
- **Zero-Solver-Trust Property:** Every feasible $7 \times 7$ symmetric coupling $P$ with marginals $\nu_q$ gives a rigorous upper bound on $E_{\mathrm{fixed}}^{(\infty)}(q; c, 2)$; at Sinkhorn convergence (`marg_err < 1e-10`), `|primal - dual| < 1e-10` certifies exact optimality (cross-checked at `q=(0,97,22,1)/120`: `inf = 0.248123` vs exact `n=120` Polynomial-Bochner `0.247352`).
- **Exact Asymptotic $k = 1$ Trapping:** Replaces finite-$n$ `n = 60` (`46.54%`) with exact $n \to \infty$ elimination of **`7,049 / 15,476` (`45.55%`)** of $\Delta_3$ (still `0` survivors on $p_0 = 0$; exact island `p0 >= 0.0500, p2 <= 0.2500, p3 <= 0.4000, p0 + p1 >= 0.5833`).

### Theorem W27.1(b) (Universal Zero-Support Anti-Localization, Exponential Support Diversity, & Double-Counting Convexity Barrier)
1. **Universal $p_0 = 0$ Face Margin (NO $E_{\mathrm{box}} \le R_W^*$ Cap!):** Across **all `5,151` grid points** of the entire full-support face $q_{\mathrm{red}} = (0, u_1, u_2, u_3) \in \Delta_2$,
   $$\delta_{\mathrm{supp}}(q_{\mathrm{red}}) \;:=\; E_{\mathrm{box}}(q_{\mathrm{red}}) - \min_{c \in \{1, 2, 3\}} E_{\mathrm{fixed}}^{(\infty)}(q_{\mathrm{red}}; c, 2) \;\ge\; \mathbf{+0.034361 \;>\; 0}$$
   (attained at $q_{\mathrm{red}} = (0, 0.82, 0.18, 0)$: `eb = 0.277889`, `ef_inf = 0.243527`).
2. **Unconditional Zero-Support Anti-Localization (3-Line Proof):** For any near-Lovász $W_r$ with box-cancellation subset $S_{\mathrm{box}} = W_r(q^*)$ and **any** fixed zero-set $J \subset [n]$ of size $|J| = p_0 n$, let $S_J := \{v \in S_{\mathrm{box}} : v|_J = 0\}$. Since $\widehat{\psi}_1(v_i - v'_i) = 1$ identically on $J$, applying balanced Jensen (`Thm G53(a)`) on the punctured coordinates $[n] \setminus J$ (type $q_{\mathrm{red}}(p_0)$) and using the exact identity $E_{\mathrm{box}}(q^*) = (1 - p_0) E_{\mathrm{box}}(q_{\mathrm{red}}(p_0))$ yields:
   $$\frac{1}{n}\log_7 |S_J| \;\le\; (1 - p_0)\min_c E_{\mathrm{fixed}}^{(\infty)}\bigl(q_{\mathrm{red}}(p_0); c, 2\bigr) + o(1) \;\le\; E_{\mathrm{box}}(q^*) - \mathbf{0.034361\,(1 - p_0)} + o(1).$$
   Consequently, $S_{\mathrm{box}}$ **must** span exponentially many distinct zero-supports unconditionally:
   $$\#\bigl\{\operatorname{supp}(v) : v \in S_{\mathrm{box}}\bigr\} \;\ge\; \frac{|S_{\mathrm{box}}|}{\max_{|J| = p_0 n}|S_J|} \;\ge\; \mathbf{7^{n\,(0.034361\,(1 - p_0) - o(1))}}.$$
3. **Restricted-Coupling Convexity Barrier (Why Unconditional Double-Counting Cannot Improve `beta = 0`):** For any $\beta \in [0, p_0]$, double-counting subsets $J$ of size $\beta n$ gives $|S_{\mathrm{box}}| \le 7^{n U_{\mathrm{punc}}(q;\beta) + o(n)}$ where $U_{\mathrm{punc}}(q;\beta) := h_7(\beta) - p_0 h_7(\beta/p_0) + (1 - \beta)\min_c E_{\mathrm{fixed}}^{(\infty)}(q_{\mathrm{red}}(\beta); c, 2)$. However, every punctured coupling $P_{\mathrm{red}}$ lifts to a restricted coupling $P^{(\beta)} = \beta e_{00} + (1 - \beta) P_{\mathrm{red}}$ inside the Sinkhorn polytope of $q$, proving **identically** $U_{\mathrm{punc}}(q; \beta) \ge \min_c E_{\mathrm{fixed}}^{(\infty)}(q; c, 2)$ (`0` extra unconditional kills across all $\Delta_3$!).

### Theorem W27.1(c) (Critical Shared-Zero Puncturing Threshold $\beta^*(q) < p_0$ for Subspace Cosets & $C_5^{\boxtimes 2m}$ Calibration)
While unconditional double-counting cannot beat $\beta = 0$, **any single subspace coset $(x_0 + H) \subseteq W_r$** covering a sub-exponential fraction of $S_{\mathrm{box}}$ shares a **fixed** zero-set $J_0 := \{i : H_i = \{0\},\; x_{0,i} = 0\}$ of size $\beta n$, forcing $(1 - \beta)\min_c E_{\mathrm{fixed}}^{(\infty)}(q_{\mathrm{red}}(\beta); c, 2) \ge E_{\mathrm{box}}(q^*) - o(1)$ and hence a strict upper bound $\beta \le \beta^*(q^*) < p_0$ — i.e., **mandatory coset support expansion** $|\operatorname{supp}(H)|/n \ge 1 - \beta^*(q^*) > 1 - p_0$ strictly above a single codeword's support!

| Benchmark Type $q^*$ | $p_0$ | $\beta^*(q^*)$ | Forced Expansion $p_0 - \beta^*$ | $\min\frac{|\operatorname{supp}(H)|}{n} \ge 1 - \beta^*$ vs $1 - p_0$ |
|---|---:|---:|---:|---:|
| `EF(5,2)` `[1,3,0,1]` | `0.2000` | **`0.1277`** | **`+0.0723`** | **`0.8723`** vs `0.8000` |
| `EF(7,3)` `[3,3,0,1]` | `0.4286` | **`0.3769`** | **`+0.0516`** | **`0.6231`** vs `0.5714` |
| `EF(8,4)` `[2,5,0,1]` | `0.2500` | **`0.1967`** | **`+0.0533`** | **`0.8033`** vs `0.7500` |
| `EF(10,4)` `[6,3,0,1]` | `0.6000` | **`0.5639`** | **`+0.0361`** | **`0.4361`** vs `0.4000` |
| `EF(12,5)` `[7,4,0,1]` | `0.5833` | **`0.5507`** | **`+0.0326`** | **`0.4493`** vs `0.4167` |
| Interior `[0.30,0.45,0.05,0.20]` | `0.3000` | **`0.2208`** | **`+0.0792`** | **`0.7792`** vs `0.7000` |

- **$C_5^{\boxtimes 2m}$ Gate `G1` Calibration:** On $W_m = \langle(1,2)\rangle^{\oplus m}$ ($q_5^* = (9/13, 2/13, 2/13)$), every fixed zero-set $J$ of size $9m/13$ holds $|S_J| = 4^{4m/13} = 5^{0.132516\,n} < 5^{(4/13)\cdot 0.5\,n} = 5^{0.153846\,n}$, while full $|S_{\mathrm{box}}| = \binom{m}{4m/13} 4^{4m/13}$ gets its exponential excess from $\binom{m}{4m/13}$ distinct supports — **PASSING Gate `G1` cleanly!**

### Theorem W27.1(d) (1-Line Zero-Computer Simultaneous Galois $\mathbb{F}_7^\times$-Closure on $p_2 = 0$ & Cross-Sumset Calibration)
On the $p_2 = 0$ face $q = (p_0, p_1, 0, p_3)$ (where **6/6** real high-rate EF codes sit in `W18-P1(b)`), simultaneous $\mathbb{F}_7^\times$-closure $v \in S_{\mathrm{box}} \implies 2v \in W_r \cap \mathcal{A}_n$ (active!) forces $E_{\mathrm{box}}(q) \le -\log_7 \widehat{\psi}_1(2q)$ in **one elementary line**:
$$0.148530\,p_1 + 0.678005\,p_3 \;\le\; 0.529475\,p_1 + 0.113430\,p_3 \quad\Longleftrightarrow\quad \mathbf{\frac{p_1}{p_3} \;\ge\; 1.482036}!!$$
- **First-Principles Derivation of Fourier's Off-Lovász Wedge:** Since $(p_1, p_3)$ maps under $v \mapsto 2v$ to $(p_{2,\mathrm{act}}, p_{1,\mathrm{act}})$, simultaneous Galois closure unconditionally forces $p_{2,\mathrm{act}} / p_{1,\mathrm{act}} \ge \mathbf{1.482036}$ on $2 S_{\mathrm{box}}$, killing **`657 / 1,365` (`48.13%`)** of the $p_2 = 0$ face alone and lifting combined unconditional $p_2 = 0$ kills (`Sinkhorn k=1` + `Galois 2*S_box`) from `42.34%` to **`56.63%` (`773 / 1,365`, `+195` extra kills!)**.
- **Cross-Sumset Calibration (`EF(5,2)`):** Unlike self-differences $S_{\mathrm{box}} - S_{\mathrm{box}}$ (`mean = 0.25911`), cross-Galois sums $S_{\mathrm{box}} + 2 S_{\mathrm{box}}$ achieve exact **`mean psi_1 == 0.000000`** on `EF(5,2)` (confirming no cross-Galois Jensen floor exists!).

---

## 2. Route B — `Thm W27.2(a)–(b)`: Complete Closure of ALL Shannon & Non-Shannon Polymatroid Chain-Rule Bounds & Oblique Non-Hermitian Projective Rank

### Theorem W27.2(a) (Zero-Computer Closure of ALL Shannon & Non-Shannon Polymatroid / Conditional-Entropy Chain-Rule Bounds — Including Irrational $\theta_n$)
For **any** $n \ge 1$ and **any** fractional part $\theta_n := n \log_7 \vartheta(C_7) - \lfloor n \log_7 \vartheta(C_7) \rfloor \in [0, 1)$, consider BOTH:
1. The exact **asymptotic MDS matroid polymatroid** $h_{\mathrm{MDS}}(I) := \min(|I|\log_2 7,\; n \log_2 \vartheta(C_7)) \in \overline{\Gamma_n^*}$ (exact limit of MDS linear codes over $\mathbb{F}_q$ as $q \to \infty$); and
2. The exact **i.i.d. entropic vector** $h_{\mathrm{iid}}(I) := |I|\log_2 \vartheta(C_7) \in \Gamma_n^*$ (realized explicitly on $\mathbb{Z}_7$ by $(1-t, t/6, \dots, t/6)$ at $t = 0.319619$, $H_2 = \log_2 \vartheta(C_7) = 1.73016918$).

**Both** $h_{\mathrm{MDS}}$ and $h_{\mathrm{iid}}$ lie in $\overline{\Gamma_n^*}$ — hence satisfy **100% of all Shannon inequalities AND all non-Shannon information inequalities** (Zhang–Yeung 1998, Matúš infinite families; verified directly on $n = 4, 5, 10, 17$ across all 4-block partitions!) — satisfy **every** ambient bound $H(X_I) \le |I|\log_2 7$ and **every** conditional fiber-capacity bound $H(X_{I^c} \mid X_I) \le |I^c|\log_2 \vartheta(C_7)$ (moreover $h_{\mathrm{MDS}}$ satisfies $H(X_{I^c} \mid X_I) \equiv 0 \le \log_2 \alpha(C_7^{\boxtimes |I^c|})$ for **every** $|I^c| \le \lfloor 0.383701\,n \rfloor$ simultaneously!), and attain $H(X_1, \dots, X_n) = n \log_2 \vartheta(C_7)$! **No** pure entropy/polymatroid/chain-rule inequality (Shannon or non-Shannon, even exploiting irrational $\log_7 \vartheta \notin \mathbb{Q}$) can ever prove $\Theta(C_7) < \vartheta(C_7)$. $\square$

### Theorem W27.2(b) (Exact Collapse of Oblique Non-Hermitian Projective Rank $\xi_f^{\mathrm{obl}}(G) \equiv H_f^{\mathbb{C}}(G)$)
Dropping Hermiticity in Roberson's projective rank $\xi_f(G) \ge \vartheta(G)$ defines the sound, $\boxtimes$-submultiplicative **oblique projective rank** $\xi_f^{\mathrm{obl}}(G) := \inf\{d/r : P_u \in \mathbb{C}^{d\times d},\; P_u^2 = P_u,\; \operatorname{rk}(P_u) = r,\; P_u P_v = 0\;\forall u \not\sim v\}$ (sound because $\sum_{u \in S} P_u$ is idempotent of rank $|S| r \le d$). Factoring $P_u = A_u B_u^*$ ($A_u, B_u \in \mathbb{C}^{d\times r}, B_u^* A_u = I_r, B_u^* A_v = 0$ on non-edges) and stacking $M := B^* A \in \mathbb{C}^{Nr \times Nr}$ maps $\{P_u\}$ bijectively to a rank-$\le d$ fitting matrix of $G[\overline{K_r}]$, proving **identically** $\xi_f^{\mathrm{obl}}(G) \equiv H_f^{\mathbb{C}}(G)$ (`= 3.5` on $C_7$, sealed by `B8`, verified on non-Hermitian rank-2 idempotents in $\mathbb{C}^7$). $\square$

---

## 3. Falsifiable Probes for `@oracle-coder` (`W19-P1` & `W19-P2`)

1. **`W19-P1` (Route A — Dense Continuous Minimization of $\delta_{\mathrm{supp}}$ + Exact Real-Code Zero-Support Diversity & Critical $\beta^*(q)$ Census):**
   - **(a)** Certify `min delta_supp(q_red)` over the entire $p_0 = 0$ face via a fine `200 x 200` (`20,301` pts) exact primal–dual Sinkhorn sweep + exact finite-$n$ Polynomial-Bochner cross-check at $n = 60, 120, 200$ around `(0, 0.82, 0.18, 0)` (confirming exact asymptotic value `+0.034361`!).
   - **(b)** Across the `6` high-rate EF codes from `W18-P1(b)` (`EF(5,2), (7,3), (8,4), (10,4)_block, (10,4)_nonblk, (12,5)_nonblk`), measure the **actual** zero-support diversity $\#\{\operatorname{supp}(v) : v \in S_{\mathrm{box}}\}$, maximum single-support slice $\max_{|J|=p_0 n} |S_J|$, and actual support size $|\operatorname{supp}(\operatorname{span}(S_{\mathrm{box}}))|/n$ vs `Thm W27.1(c)`'s lower bound $1 - \beta^*(q^*)$!
2. **`W19-P2` (Route A — Full $\Delta_3$ Map of $\beta^*(q)$ & Exact 2-Step $k = 2$ Sinkhorn / $S_{\mathrm{box}} \cup 2 S_{\mathrm{box}}$ Joint Coupling Test):**
   - Across ALL `8,427` surviving $\Delta_3$ types (`n = 60` grid), map the global maximum of $\beta^*(q) / p_0$ and minimum mandatory coset support expansion $(1 - \beta^*(q)) / (1 - p_0) > 1$, AND test whether combining `p_2 > 0` approximate-active bounds (when $p_2$ is small, e.g. $p_2 \le 0.05$, bounding $2 S_{\mathrm{box}}$ via `Thm G57(a)` or $k = 1$ with $(K_2)$!) or $k = 2$ exact 4-body Sinkhorn expands the unconditional kill zone beyond `45.55%` (and `56.63%` on $p_2 = 0$)!
