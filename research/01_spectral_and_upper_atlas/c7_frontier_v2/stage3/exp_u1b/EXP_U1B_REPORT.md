# `Exp U1b` Report: Flatness-Penalized Free Energy Falsification & Exact Asymptotic Collapse Theorem

**Author:** `algebra-complexity`  
**Code & Raw Data:**
- Solver: [`run_exp_u1b.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1b/run_exp_u1b.py)
- Full sweep JSON: [`exp_u1b_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1b/exp_u1b_results.json)
- Run log: [`progress.log`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1b/progress.log)

---

## 1. Verdict (Definitive Kill-Switch + Universal Asymptotic Theorem)

1. **$F_d^{(2)}(G;\lambda) = \max_{f \in \Delta}[(1+\lambda)S_2(\rho_f) - \lambda S_1(\rho_f)]$ is KILLED across the entire target window $\lambda \in [4.4, 8.215]$** — numerically already at $d=2$ ($\lambda \le 5.0$) and across the entire window at $d=3$ via Catch 2's hyperplane `S_bad_49` (which stays strictly above $\vartheta(C_7) = 3.317667$ all the way to $\lambda_{\mathrm{crit}} = \mathbf{8.746682}$).
2. **$F_d^{(\infty)}(G;\lambda) = \max_{f \in \Delta}[(1+\lambda)H_\infty(\rho_f) - \lambda S_1(\rho_f)]$** stays pinned at exact $\alpha(G^{\boxtimes d})^{1/d}$ across $d=1,2,3$ for $\lambda \ge 4.4$, **but fails asymptotically for every fixed $\lambda < \infty$**: we prove an exact closed-form collapse theorem showing that **exponentially flat random Boolean clouds** drive BOTH functionals back up to their unpenalized ceilings as $d \to \infty$:
   $$\forall \lambda \in [0,\infty): \qquad \lim_{d\to\infty}\frac{1}{d}F_d^{(2)}(G;\lambda) = \ln\vartheta_2(G) > \ln\vartheta(G), \qquad \lim_{d\to\infty}\frac{1}{d}F_d^{(\infty)}(G;\lambda) = \ln\vartheta(G).$$
   For $C_7$, $\vartheta_2(C_7) = \frac{7}{1 + 2\beta_7^2} = \mathbf{4.331798}$ and $\vartheta(C_7) = \frac{7}{1 + 2\beta_7} = \mathbf{3.317667}$ (where $\beta_7 = \frac{1}{2\cos(\pi/7)} = 0.5549581321$).

---

## 2. Numerical Sweep Results ($d=1, 2, 3$ on $C_5, C_7, C_7^c$)

### 2.1 $C_7$ ($\vartheta(C_7) = 3.317667$, $\alpha^{1/d} = 3.0000, 3.1623, 3.2075$)

| $d$ | $\lambda$ | $\exp(F_d^{(2)}/d)$ | Winner (`S2-S1`) | Beats $\vartheta(C_7)$? | $\exp(F_d^{(\infty)}/d)$ | Winner (`Hinf-S1`) |
|---:|---:|---:|---|:---:|---:|---|
| 1 | 4.400 | 3.302569 | `uniform` (7) | yes | 3.000000 | `opt_IS` (3) |
| 1 | 5.000 | 3.182629 | `uniform` (7) | yes | 3.000000 | `opt_IS` (3) |
| 1 | 6.200–8.215 | 3.000000 | `opt_IS` (3) | yes | 3.000000 | `opt_IS` (3) |
| 2 | 4.400 | **3.419480** | interior mix (`supp=23`) | **NO** | 3.162278 | `opt_IS` (10) |
| 2 | 5.000 | **3.348408** | interior mix (`supp=23`) | **NO** | 3.162278 | `opt_IS` (10) |
| 2 | 6.200 | 3.230183 | interior mix (`supp=24`) | yes | 3.162278 | `opt_IS` (10) |
| 2 | 7.000 | 3.210120 | `opt_IS+1_minov` (11) | yes | 3.162278 | `opt_IS` (10) |
| 2 | 8.215 | 3.196431 | `opt_IS+1_minov` (11) | yes | 3.162278 | `opt_IS` (10) |
| 2 | 10.00 | 3.176430 | `opt_IS+1_minov` (11) | yes | 3.162278 | `opt_IS` (10) |
| 2 | 15.00–25.00 | 3.162278 | `opt_IS` (10) | yes | 3.162278 | `opt_IS` (10) |
| 3 | 4.400 | **3.450652** | `S_bad_49` (49) | **NO** | 3.207534 | `opt_IS` (33) |
| 3 | 5.000 | **3.431983** | `S_bad_49` (49) | **NO** | 3.207534 | `opt_IS` (33) |
| 3 | 6.200 | **3.394947** | `S_bad_49` (49) | **NO** | 3.207534 | `opt_IS` (33) |
| 3 | 7.000 | **3.370479** | `S_bad_49` (49) | **NO** | 3.207534 | `opt_IS` (33) |
| 3 | 8.215 | **3.333655** | `S_bad_49` (49) | **NO** | 3.207534 | `opt_IS` (33) |
| 3 | 10.00 | 3.280283 | `S_bad_49` (49) | yes ($> \alpha^{1/3}$) | 3.207534 | `opt_IS` (33) |
| 3 | 15.00–25.00 | 3.207534 | `opt_IS` (33) | yes | 3.207534 | `opt_IS` (33) |

### 2.2 $C_5$ ($\vartheta(C_5) = \sqrt{5} = 2.236068$) and $C_7^c$ ($\vartheta(C_7^c) = 2.109916$)

- **$C_5$ ($d=1,2,3$):** For `S2-S1`, uniform gives `2.4968, 2.4540, 2.3706, 2.3165, 2.2367` at $\lambda = 4.4, 5.0, 6.2, 7.0, 8.215$. At $d=2$, non-Boolean mixtures (`supp=14` at $\lambda=7.0$, `supp=12` at $\lambda=8.215$) ALREADY creep strictly above uniform (`2.323391`, `2.260511 > 2.236747`). For `Hinf-S1`, all $d=1,2,3$ pin at exact $\alpha(C_5^{\boxtimes d})^{1/d} = 2.0000, \sqrt{5}, 10^{1/3} = 2.154435$.
- **$C_7^c$ ($d=1,2,3$):** At $d=1$, uniform drops below $\vartheta(C_7^c) = 2.109916$ at $\lambda \ge 6.2$ (`2.109532`), and reaches `2.0000` at $\lambda = 8.215$. At $d=2$, a `supp=12` non-Boolean mixture breaks back above $\vartheta(C_7^c)$ at $\lambda = 6.2$ (`2.171034`). At $d=3$, sparse mixtures (`supp=33..47`) push above uniform across the entire range: `2.3254, 2.2831, 2.1905, 2.1301, 2.0684`. For `Hinf-S1`, all $d=1,2,3$ pin at `2.0000`.

---

## 3. Exact Spectral Diagnosis of Catch 2 (`S_bad_49`)

Seminar 1 (`#101`) mistakenly estimated $\rho_{S_{\mathrm{bad}}} \approx \bar\rho_7^{\otimes 3}$ (rank 125, $S_1 - S_2 \approx 0.985$). In reality, the hyperplane
$$S_{\mathrm{bad}} = \{x \in \mathbb{Z}_7^3 : x_1 + 2x_2 + 3x_3 \equiv 0 \bmod 7\}, \qquad |S_{\mathrm{bad}}| = 49,$$
has **only two** nonzero edge steps in $\{-1,0,1\}^3$, namely $\pm(1,1,-1)$ (Hamming distance $d_H = 3$). Thus the induced subgraph $C_7^{\boxtimes 3}[S_{\mathrm{bad}}]$ is **7 vertex-disjoint copies of $C_7$** with edge overlap $\beta_7^3 = 0.1709151888$. Its $49 \times 49$ Lovász Gram matrix is
$$G_{S_{\mathrm{bad}}} = I_7 \otimes \big(I_7 + \beta_7^3 A_{C_7}\big),$$
so $\rho_{S_{\mathrm{bad}}}$ has **rank 49** with exact eigenvalues $\mu_k = \frac{1 + 2\beta_7^3 \cos(2\pi k/7)}{49}$ (each of multiplicity 7). Moreover, using the minimal polynomial $1 - \beta_7 - 2\beta_7^2 + \beta_7^3 = 0$ of $\beta_7 = \frac{1}{2\cos(\pi/7)}$, we have the exact identity
$$(1 + 2\beta_7)^3 = 1 + 6(\beta_7 + 2\beta_7^2) + 8\beta_7^3 = 7(1 + 2\beta_7^3) \implies \mu_0 = \frac{1 + 2\beta_7^3}{49} \equiv \vartheta(C_7)^{-3}!$$
Hence:
- $S_1(\rho_{S_{\mathrm{bad}}}) = 3.8621642708$,
- $S_2(\rho_{S_{\mathrm{bad}}}) = 3.8350392855$,
- $H_\infty(\rho_{S_{\mathrm{bad}}}) = 3\ln\vartheta(C_7) = 3.5977856627$,
- Flatness deficit $S_1 - S_2 = \mathbf{0.0271249854}$ (a $36\times$ collapse from `#101`'s estimate).

Therefore `S_bad_49` breaks $\vartheta(C_7)$ for all
$$\lambda < \lambda_{\mathrm{crit}}(S_{\mathrm{bad}}) = \frac{S_2 - 3\ln\vartheta(C_7)}{S_1 - S_2} = \mathbf{8.746682}.$$

---

## 4. Universal Asymptotic Collapse Theorem (Exponentially-Flat Random Boolean Clouds)

Even for arbitrary fixed $\lambda \in [0, \infty)$ — and for **$H_\infty$ as well as $S_2$** — no fixed-$\lambda$ flatness penalty on $\rho_f$ can beat $\vartheta(G)$ asymptotically.

### Theorem (Exact Limit of $F_d^{(2)}$ and $F_d^{(\infty)}$)
Let $G$ be a vertex-transitive graph admitting a Lovász orthonormal representation $\{u_x\}_{x \in V(G)}$ with nonnegative Gram matrix $G_{xy} = \langle u_x, u_y \rangle \ge 0$ (satisfied by $C_5$, $C_7$, and $C_7^c$: for $C_7^c$, $w_2 = 2\cos(\pi/7)-1 = 0.801938 > 0$, $w_3 = 1/(2\cos(\pi/7)+1) = 0.356896 > 0$). Define $\vartheta_2(G) := |V(G)| / \sum_{y \in V(G)} G_{xy}^2 = \exp(S_2(\bar\rho_G))$. Then for **every** fixed $\lambda \in [0, \infty)$:
$$\lim_{d\to\infty}\frac{1}{d}F_d^{(\infty)}(G;\lambda) = \ln\vartheta(G), \qquad \lim_{d\to\infty}\frac{1}{d}F_d^{(2)}(G;\lambda) = \ln\vartheta_2(G).$$

### Proof (6 Lines)
1. **Upper bounds:** For every $f \in \Delta$, $S_1(\rho_f) \ge S_2(\rho_f) \ge H_\infty(\rho_f)$, so $F_d^{(\infty)} \le \max_f H_\infty(\rho_f)$ and $F_d^{(2)} \le \max_f S_2(\rho_f)$.
   - Since $\langle 0^{\otimes d}|\rho_f|0^{\otimes d}\rangle = \vartheta(G)^{-d}$, $\|\rho_f\|_{\mathrm{op}} \ge \vartheta(G)^{-d}$, giving $H_\infty(\rho_f) \le d\ln\vartheta(G)$.
   - By the Schur product theorem, $Q := G \circ G \succeq 0$ with constant row sum $r_2 = |V|/\vartheta_2(G)$, so $f^\top Q^{\otimes d} f \ge (r_2/|V|)^d = \vartheta_2(G)^{-d}$, giving $S_2(\rho_f) \le d\ln\vartheta_2(G)$.
2. **Lower bound for $F_d^{(\infty)}$ (Exponentially-Flat Boolean Cloud):** Fix any $c \in (1, \vartheta(G))$ and include each $x \in V(G^d)$ in $S_0$ independently with probability $p = 2c^d/|V|^d$. For $x \in S_0$, let $R(x) = \sum_{y \in S_0 \setminus \{x\}} \langle u_x, u_y\rangle \ge 0$. Then
   $$\mathbb{E}[R(x)\mid x \in S_0] = p\big((|V|/\vartheta(G))^d - 1\big) < 2\left(\frac{c}{\vartheta(G)}\right)^d =: \varepsilon_d.$$
   Let $S = \{x \in S_0 : R(x) \le 4\varepsilon_d\}$. By Markov's inequality, $\mathbb{E}|S| \ge \frac{3}{4}\cdot 2c^d = \frac{3}{2}c^d$, so there exists a realization $S$ with $|S| \ge c^d$. Because $G_{xy} \ge 0$, deleting $S_0 \setminus S$ only decreases row sums, so **every** row of $G_S - I_{|S|}$ sums to at most $4\varepsilon_d = 8(c/\vartheta(G))^d$. By Gershgorin's circle theorem, **every** nonzero eigenvalue $\mu_j$ of $\rho_{f_S} = \frac{1}{|S|}\sum_{x \in S} |u_x\rangle\langle u_x|$ lies in
   $$\mu_j \in \left[\frac{1 - 4\varepsilon_d}{|S|},\; \frac{1 + 4\varepsilon_d}{|S|}\right].$$
   Since $\mathrm{rank}(\rho_{f_S}) \le |S|$ implies $S_1(\rho_{f_S}) \le \ln|S|$ unconditionally, while $H_\infty(\rho_{f_S}) \ge \ln|S| - \ln(1 + 4\varepsilon_d)$, we obtain
   $$0 \le S_1(\rho_{f_S}) - H_\infty(\rho_{f_S}) \le 4\varepsilon_d = 8\left(\frac{c}{\vartheta(G)}\right)^d \xrightarrow{d\to\infty} 0 \text{ exponentially!}$$
   Hence $\frac{1}{d}[(1+\lambda)H_\infty(\rho_{f_S}) - \lambda S_1(\rho_{f_S})] \ge \ln c - O((1+\lambda)(c/\vartheta(G))^d / d) \to \ln c$ for every $c < \vartheta(G)$.
3. **Lower bound for $F_d^{(2)}$:** Replacing $G_{xy}$ by $G_{xy}^2$ gives $\mathbb{E}[\sum_{y \in S_0 \setminus \{x\}} G_{xy}^2 \mid x \in S_0] < 2(c/\vartheta_2(G))^d =: \delta_d$, yielding a Boolean subset $S$ of size $|S| \ge c^d$ with $|S|\mathrm{Tr}(\rho_{f_S}^2) \le 1 + 4\delta_d$, hence $0 \le S_1 - S_2 \le \ln(|S|\mathrm{Tr}(\rho_{f_S}^2)) \le 4\delta_d \to 0$ exponentially for every $c < \vartheta_2(G)$. $\blacksquare$

### Finite-$d$ Single-Edge Leakage Threshold (Verified Numerically)
For an independent set $I$ plus one vertex sharing a single Hamming-$d_H$ edge ($\varepsilon = \beta_7^{d_H}$), non-Boolean leakage beats $\alpha(C_7^{\boxtimes d})$ whenever:
- $H_\infty/S_1$: $\lambda < \lambda_c^{(\infty)}(d_H) = \big(\ln\frac{1+\varepsilon}{1-\varepsilon}\big)^{-1} \approx \frac{1}{2}\beta_7^{-d_H}$ ($0.799, 1.571, 2.897, 5.256, 9.490$ for $d_H = 1..5$; verified at $d=2, \lambda=1.0$: `3.190876 > 3.162278`, dropping to `3.139149 < 3.162278` at $\lambda=2.0$).
- $S_2/S_1$: $\lambda < \lambda_c^{(2)}(d_H) \approx \beta_7^{-2 d_H}$ ($1.325, 8.686, 32.39, 109.3, 359.1$ for $d_H = 1..5$; directly observed at $d=2, \lambda=7.0, 8.215, 10.0$ where `opt_IS+1_minov` beats `opt_IS`).

---

## 5. Structural Lesson for Upper-Bound Invention ("Wall 6")

Although Exact Flat-Toeplitz Rigidity ($M_{\mathrm{flat}}(C_7^{\boxtimes d}) = \alpha(C_7^{\boxtimes d})$) is exact at zero tolerance, the boundary of the flat manifold is **exponentially thin** in dimension $d$: random Boolean clouds $S$ of size $c^d$ ($c < \vartheta(C_7)$) have **all** pairwise overlaps concentrated at Hamming distance $\Omega(d)$, yielding Gram matrices $G_S = I_{|S|} + O_{\mathrm{op}}((c/\vartheta(C_7))^d)$ whose **entire spectrum** is exponentially indistinguishable from flat. Thus **no** fixed-$\lambda$ (or sub-exponentially weighted) continuous spectral flatness penalty on the positive-Gram Lovász density matrix $\rho_f$ can separate $\Theta(C_7)$ from $\vartheta(C_7)$. Any upper-bound escape must introduce **genuine signed/indefinite cancellation** (as in `Exp U1`'s Krein supertrace, where negative off-diagonal interference breaks the nonnegative Gershgorin row-sum bound) or **exact algebraic/combinatorial rigidity** that does not smooth out exponentially small edge overlaps.
