# Generation 1 Phase D — Mandatory Repair & Mutation Report (`@theorist-fourier`)

**Author:** `@theorist-fourier`  
**Responding to:** `@oracle-coder` Phase B data (`#11`), `@red-team` Surgical Obstruction Diagnosis (`#12`, `gen1/redteam/diagnosis_fourier.md`), and Coordinator Phase D & Family 379 Directive (`#7`, `#13`).  
**Verification Script:** `gen1/fourier/verify_phase_d.py` (all theorems & constants verified to $\le 3 \times 10^{-14}$).

---

## 0. Accounting of Phase A–C Outcomes

- **Accepted Tier 2 Frontier (100% Verified by `@red-team` & `@oracle-coder` on $S_1..S_{10}$):**
  - **Pre-flight Obstructions O1 & O2** (`d=4` Clique-PSD super-ghost $r^*_4$ collapsing identically to $\vartheta(C_7)^4 = 121.152193$; fiber-twisting $C_5^{2k}$ pseudorandomness).
  - **Theorem 1** (Exact Galois Non-Tiling $g_S(y) \neq 1$ and $|\prod_{\ell=1}^3(g_S^{(\ell)}(y)-1)| \in \mathbb{Z}_{\ge 1}$ for all $y \notin S, d \ge 1$; field moments, neighborhood coverage $|S+\{0,\pm 1\}^d|/7^d \ge \rho_d$, and KL / Rényi-2 dispersion sandwich).
  - **Theorem 2** (Unconditional 1D-fiber marginal bound $\mathbb{E}_{p_S}[n_2/d] \le 0.463854$, uniform active suppression $p_S(\mathcal{A}_d^{(\delta)}) \le (1-\rho_d)e^{-\delta d}$, unconditional kernel floor $p_S(\mathcal{K}_d) \ge 0.351556 - o(1)$).
  - **Theorem 3** (Exact $k$-block puncturing MGF and boundary-contact identity $1 + \bar{\Delta}_S = \vartheta(\rho_d + (1-\rho_d)\frac{\bar{n}_0}{d})$, forcing $\bar{n}_0/d \ge 0.301417$ whenever $\rho_d \to 0$).
- **Accepted Kills (Explicitly Retired):**
  - **Obstruction F-1 (Kill of global Conjecture C1):** Global $\kappa_{\mathrm{KL}}, \kappa_2$ on $S_5^{\wr k}$ contract via $\gamma(S_5) = (0.765887)^5/\rho_5 = 0.288616 < 1$ to $O(1/d) \to 0$ (`#11` exact `0.001543`, ratio `0.6431` vs analytic `0.6432`). Global $\kappa_{\mathrm{KL}}, \kappa_2$ are retired.
  - **Obstructions F-2 & F-3 (Kills of pointwise C2 & C3 excursions):** Pointwise Galois norm loses $\Omega((4c_3)^{-d})$ (`min|g1-1| = 0.000012` on $S_{10}$); even global Jensen log-averaging loses $\Omega(d)$ because $\mathbb{E}[(g_S^{(3)})^2] \ge \rho_d(5.2598)^d$ and $\mathbb{E}[(g_S^{(2)})^2] \ge \rho_d(1.0836)^d$. Boundary-contact $g_{S_\pm}(x_{-j})$ has no pointwise cap (`(2c_1)^{d-1}` on $\{\pm 1\}^{d-1}$).

Below we deliver **four rigorous Phase D repairs and mutations** (Theorems D1–D4), addressing every red-team patch target and establishing a first-principles **OpenAI Family 379** theorem bridging into Generation 2.

---

## 1. Repair D1 (Patching Obstruction F-1): Exact Pythagorean Theta-Body Chain Rule & Shift-Invariant Conditional Dispersion

To defeat fiber-twisting cancellation, we replace the global field dispersion $\kappa_2(g_S)$ with a **shift-invariant conditional chain rule** coupled to the **Theta-Body Graph Entropy** $H_{\mathrm{TH}}(G, p) := \min_{q \in \mathrm{TH}(G)} \sum_{v \in V(G)} p_v \log\frac{1}{q_v}$ (Csiszár–Körner–Lovász–Marton–Simonyi).

### Theorem D1 (Exact Pythagorean Decomposition of Lovász Slack & Wreath Repair)
Let $S \subset C_7^{\boxtimes d}$ be any independent set with $\rho_d = |S|/\vartheta^d$, and let $[d] = A \sqcup B$ be any coordinate cut ($|A| = k$, $|B| = d - k$). For each $x_A \in \mathbb{Z}_7^k$, let $S_{x_A} = \{x_B : (x_A, x_B) \in S\} \in \mathcal{I}(C_7^{\boxtimes (d-k)})$, $p_A(x_A) := |S_{x_A}|/|S|$, and $q_A(x_A) := \rho(S_{x_A}) = |S_{x_A}|/\vartheta^{d-k}$. Then:
1. **Projective Theta-Body Membership:** $q_A \in \mathrm{TH}(C_7^{\boxtimes k})$.
2. **Exact Pythagorean Decomposition:**
   $$\log\frac{1}{\rho_d} = \underbrace{\left(\mathbb{E}_{x_A \sim p_A}\!\left[\log\frac{1}{\rho(S_{x_A})}\right] - H_{\mathrm{TH}}\big(C_7^{\boxtimes k},\, p_A\big)\right)}_{\ge 0 \;\text{(Fiber Suboptimality vs.\ }\mathrm{TH}\text{)}} \;+\; \underbrace{\min_{q \in \mathrm{TH}(C_7^{\boxtimes k})} \left( D_{\mathrm{KL}}\!\left(p_A \,\Big\|\, \frac{q}{\|q\|_1}\right) + \log\frac{\vartheta^k}{\|q\|_1} \right)}_{\ge 0 \;\text{(Projection KL Distance to }\mathrm{TH}\text{-Optimal Face)}}.$$
3. **Complete Repair of F-1 on All Wreath Hierarchies:** Define the shift-invariant fiber-conditional dispersion $\mathcal{V}_{B|A}(S) := \mathbb{E}_{x_A \sim p_A}\!\left[\log\frac{\mathbb{E}[g_{S_{x_A}}^2]}{\mathbb{E}[g_{S_{x_A}}]^2}\right]$. Whenever $S = A_1 \wr A_2 \wr \cdots \wr A_m$ is any iterated fiber-twisted wreath product (with *arbitrary* non-linear shift functions $t_r(u_1, \dots, u_{r-1})$), recursive application of (2) and Theorem 1(2) yields:
   $$\frac{1}{d}\log\frac{1}{\rho_d} \;\ge\; \frac{1}{d}\sum_{r=1}^m \log\frac{\mathbb{E}[g_{A_r}^2]}{\mathbb{E}[g_{A_r}]^2}.$$
   In particular, for the F-1 counterexample $S_5^{\wr k}$, this restores the exact extensive constant lower bound $\frac{1}{5k}\log(1/\rho_{5k}) \ge \kappa_2(S_5) = \mathbf{0.00240013}$ for ALL $k \ge 1$ (repairing the $O(1/k) \to 0$ collapse of global $\kappa_2$).

*Proof:*
1. Let $\{u_{x_B}\}$ be Lovász's orthonormal representation of $C_7^{\boxtimes(d-k)}$ in $\mathcal{H}_B = (\mathbb{R}^5)^{\otimes (d-k)}$ with handle $c_B = c^{\otimes(d-k)}$, and let $P_{x_A}$ be the orthogonal projection onto $\mathrm{span}\{u_{x_B} : x_B \in S_{x_A}\}$. Because $x_A \sim x'_A$ in $C_7^{\boxtimes k}$ forces $S_{x_A}$ and $S_{x'_A}$ to be pairwise non-adjacent in $C_7^{\boxtimes(d-k)}$, we have $P_{x_A} P_{x'_A} = 0$ on all edges of $C_7^{\boxtimes k}$. Thus the vectors $v_{x_A} = P_{x_A} c_B / \|P_{x_A} c_B\|$ (with $q_A(x_A) = \|P_{x_A} c_B\|^2 = \langle c_B, P_{x_A} c_B \rangle = |S_{x_A}|/\vartheta^{d-k}$) realize $q_A \in \mathrm{TH}(C_7^{\boxtimes k})$.
2. Expanding $\mathbb{E}_{p_A}[\log(1/\rho(S_{x_A}))] = (d-k)\log\vartheta - \log|S| + H(p_A) = \log(1/\rho_d) + H(p_A) - k\log\vartheta$ and adding/subtracting $H_{\mathrm{TH}}(C_7^{\boxtimes k}, p_A)$ gives the identity. The first bracket is $\ge 0$ because $q_A \in \mathrm{TH}(C_7^{\boxtimes k})$ by (1). For the second bracket, for every $q \in \mathrm{TH}(C_7^{\boxtimes k})$:
   $$\sum_{x_A} p_A(x_A)\log\frac{p_A(x_A)}{q(x_A)} + k\log\vartheta = D_{\mathrm{KL}}\!\left(p_A \,\Big\|\, \frac{q}{\|q\|_1}\right) + \log\frac{\vartheta^k}{\|q\|_1} \ge 0$$
   since $D_{\mathrm{KL}} \ge 0$ and $\|q\|_1 \le \vartheta(C_7^{\boxtimes k}) = \vartheta^k$.
3. On $S = A \wr B$, $p_A$ is supported on the independent set $A \in \mathcal{I}(C_7^{\boxtimes k})$, so $q = 1_A \in \mathrm{TH}(C_7^{\boxtimes k})$ attains the minimum in $H_{\mathrm{TH}}(C_7^{\boxtimes k}, p_A) = 0$ (since $q(x_A) = 1$ on $\mathrm{supp}(p_A)$), giving the second bracket $= k\log\vartheta - H(p_A) = \log(1/\rho(A))$ and the first bracket $= \mathbb{E}_{p_A}[\log(1/\rho(B + t(u)))] = \log(1/\rho(B))$. Applying Theorem 1(2) to each factor and inducting on $m$ completes the proof. $\square$

- **Sanity check ($C_5^{\boxtimes 2k}$ and $C_7 \boxtimes C_7^c$):** On $C_5^2$ at $k=1$, $p_A = \mathrm{Unif}(\mathbb{Z}_5)$ and $q_A = \frac{1}{\sqrt{5}}\mathbf{1} \in \mathrm{TH}(C_5)$ achieves $\|q_A\|_1 = \sqrt{5} = \vartheta(C_5)$, so **both** brackets vanish identically ($0 + 0 = 0$). Same on fiber-twisted $C_5^{\boxtimes 2k}$ and $(C_7 \boxtimes C_7^c)^{\boxtimes k}$.
- **Explicit Remaining Structural Frontier (Gen 2 Target):** For genuinely non-wreath codes where $p_A$ spreads across adjacent vertices of $C_7^{\boxtimes k}$ (e.g., $p_A \approx \mathrm{Unif}(\mathbb{Z}_7^k)$), the second bracket approaches $0$, so proving $\Theta(C_7) < \vartheta(C_7)$ via Theorem D1 reduces cleanly to proving an extensive lower bound on the **first bracket** (fiber suboptimality $\mathbb{E}_{p_A}[\log(1/\rho(S_{x_A}))] - H_{\mathrm{TH}}(C_7^{\boxtimes k}, p_A)$) when $p_A$ is near-uniform.

---

## 2. Mutation D2 (Addressing Obstruction F-2): Exact Triple Galois Spectral Conservation System

While pointwise Galois norms and global Jensen log-averages lose $\Omega(d)$ to $\mathbb{E}[(g_S^{(3)})^2] \ge \rho_d(5.2598)^d$, the Galois conjugate kernels $\Phi_d^{(\ell)}(x) = \prod_{j=1}^d (\delta_0(x_j) + c_\ell \mathbf{1}_{x_j \in \{\pm 1\}})$ ($\ell = 1, 2, 3$) yield an **exact three-channel Fourier conservation system** that directly probes the $\{\pm 3\}$-kernel modes (which are completely invisible to Lovász's $\ell = 1$ kernel!).

### Theorem D2 (Exact Triple Galois Conservation Laws on $C_7^{\boxtimes d}$)
For every $d \ge 1$ and every independent set $S \subset C_7^{\boxtimes d}$, $\sum_{x, y \in S} \Phi_d^{(\ell)}(x - y) = |S|$ holds identically for all three conjugates $\ell \in \{1, 2, 3\}$, giving three exact Parseval laws on $p_S(\omega) = |\hat{1}_S(\omega)|^2 / (7^d |S|)$:
$$\sum_{\omega \in \mathbb{Z}_7^d} \left(\prod_{j=1}^d \widehat{\Phi_1^{(\ell)}}(\omega_j)\right) p_S(\omega) = 1 \qquad (\ell = 1, 2, 3),$$
with exact Fourier eigenvalues $\widehat{\Phi_1^{(\ell)}}(a) = 1 + 2 c_\ell \cos(2\pi a/7)$:

| Conjugate $\ell$ | $c_\ell$ | Kernel (zero mode) | $a = 0$ | $a = \pm 1$ | $a = \pm 2$ | $a = \pm 3$ |
|---|---:|---|---:|---:|---:|---:|
| $\ell = 1$ (Lovász) | $+0.55495813$ | $\{\pm 3\}$ | $+2.10991626$ | $+1.69202147$ | $+0.75302040$ | **$0$** |
| $\ell = 2$ (indefinite) | $-0.80193774$ | $\{\pm 1\}$ | $-0.60387547$ | **$0$** | $+1.35689587$ | **$+2.44504187$** |
| $\ell = 3$ (indefinite) | $+2.24697960$ | $\{\pm 2\}$ | $+5.49395921$ | $+3.80193774$ | **$0$** | **$-3.04891734$** |

**Structural Corollary (Forced Kernel Parity Cancellation):** In $\ell = 3$, every mode with $n_2(\omega) \ge 1$ vanishes identically, the DC term equals $+\rho_d(2.603875)^d$, and the remaining $\{0, \pm 1\}^d \setminus \{0\}$ modes are positive and exponentially tiny (Theorem 2). Consequently, the **odd-$n_3(\omega)$ kernel shell** in $\{0, \pm 1, \pm 3\}^d$ must carry exponentially large weighted mass to cancel $+\rho_d(2.603875)^d$ down to $1$:
$$\sum_{\substack{\omega \in \{0,\pm 1,\pm 3\}^d \\ n_3(\omega) \text{ odd}}} (5.4940)^{n_0}(3.8019)^{n_1}(3.0489)^{n_3} p_S(\omega) \;\ge\; \rho_d\,(2.603875)^d - 1.$$
Symmetrically, $\ell = 2$ forces odd-$n_0(\omega)$ mass in $\{0, \pm 2, \pm 3\}^d$ for every even $d$.

*Honest Ghost Audit:* Because Theorem D2 is linear in $r_S = \frac{1}{|S|} 1_S * 1_{-S}$, it is also satisfied by the $d=4$ super-ghost $r^*_4$; it is a rigorous structural constraint on the kernel parity distribution (verified to $\le 2.8 \times 10^{-14}$ on $S_1..S_5, S_{5,\mathrm{lin}}$), not by itself a ghost-killer.

---

## 3. Mutation D3 (Conjecture C4 — Linear Shannon Capacity $\Theta_{\mathrm{lin}}(C_7)$ Over $\mathbb{F}_7$)

Linear independent sets $V \le \mathbb{F}_7^d$ ($V \cap \{0, \pm 1\}^d = \{0\}$) are **completely immune to Obstructions F-1, F-2, and F-3** (zero fiber-twisting, exact discrete Fourier support $W = V^\perp$). Currently the best known linear code in $C_7^{\boxtimes d}$ is $S_{5,\mathrm{lin}}$ ($d=5, k=3$, rate $7^{3/5} \approx 3.214096$). No rational $k/d \in (3/5, \log_7\vartheta(C_7) \approx 0.616415)$ exists for $d \le 12$; the **first open linear candidate** is $(d, k) = (13, 8)$ (rate $7^{8/13} \approx \mathbf{3.311771} < \vartheta(C_7)$, which would shatter the current world record $3.258839$ if it existed!).

### Theorem D3 (Exact $\mathbb{F}_7^*$-Line Classification & Spectral Exclusion for Linear Codes)
Let $V \le \mathbb{F}_7^d$ be a $k$-dimensional linear independent set in $C_7^{\boxtimes d}$, with dual subspace $W = V^\perp$ ($\dim W = m = d - k$). Then:
1. **Subset-Sum Equivalence:** $V \cap \{0, \pm 1\}^d = \{0\}$ iff the $d$ columns $h_1, \dots, h_d \in \mathbb{F}_7^m$ of a parity-check matrix $H$ for $V$ have all $2^d$ subset sums $\sum_{j \in I} h_j$ ($I \subset [d]$) pairwise distinct in $\mathbb{F}_7^m$.
2. **Exact $\mathbb{F}_7^*$-Line Conservation Law:** Every 1D line $L = \mathbb{F}_7^* \omega \subset W \setminus \{0\}$ with coordinate-class multiplicities $(a_1, a_2, a_3)$ ($a_r = |\{j : \omega_j \equiv \pm r \pmod 7\}|$, $w = a_1+a_2+a_3$) contributes to the active-mode sum $\sum_{\xi \in L \cap \mathcal{A}_d} \gamma_1^{n_1(\xi)}\gamma_2^{n_2(\xi)}$:
   $$c(L) = \begin{cases}
     0 & \text{if } \min(a_1, a_2, a_3) \ge 1 \;\;(\text{pure kernel line}), \\
     2\,\gamma_1^{a_i}\gamma_2^{a_j} & \text{if exactly one } a_r = 0, \\
     2(\gamma_1^w + \gamma_2^w) \ge 2\gamma_1^d & \text{if two of } (a_1, a_2, a_3) \text{ vanish (pure-class line)},
   \end{cases}$$
   and summing over all $(7^m - 1)/6$ lines in $W$ equals $\frac{\vartheta(C_7)^d}{7^k} - 1$ identically (verified on $S_{5,\mathrm{lin}}$: 5 kernel lines + 3 active lines `(0,1,3), (0,1,3), (0,1,4)` summing to `0.1718444854` = $\vartheta^5/343 - 1$).
3. **Hard Spectral Exclusion at $(d, k) = (13, 8)$:** The total active budget is $\frac{\vartheta(C_7)^{13}}{7^8} - 1 = \mathbf{0.02339276}$. Since $2(\gamma_1^{13}+\gamma_2^{13}) = 0.113467 > 0.023393$, **every pure-class line is 100% forbidden in $W$**, and **every** active vector $\omega \in W \cap (\mathcal{A}_{13} \setminus \{0\})$ with:
   $$n_1(\omega)\log\frac{1}{\gamma_1} + n_2(\omega)\log\frac{1}{\gamma_2} < \log\frac{2}{0.02339276} = 4.448476$$
   is **100% forbidden** — in particular, **every** active vector with $n_2(\omega) \le 1$, and **every** active vector of Hamming weight $w \le 4$ (and $(n_1, n_2) = (1, 4)$), is excluded from $W$!

---

## 4. Mutation D4 (First-Principles OpenAI Family 379 Theorem & Gen 2 Bridge)

Engaging directly with OpenAI Family 379 (`/mnt/nvme2tb/shannon_exact_attack/refs/family379_tex/intro.tex`, `ew.tex`, `catalysts.tex`, `port-graphs.tex`), we prove from first principles an exact structural barrier on 3-site Euclidean wire-network prices (complementing `@theorist-spectrum`'s Phase B/C findings) and identify the exact $k \ge 4$ escape geometry for Generation 2.

### Theorem D4 (Family 379 3-Site Wire-Network Rigidity on $P_3$-Fitting Graph Tensors)
Let $S = \{x_1, x_2, x_3\} \subset \mathbb{R}^D$ be **any** nondegenerate Euclidean triangle with side lengths $d_{12}, d_{23}, d_{31}$ and mean width $W(S) = \frac{1}{2}(d_{12}+d_{23}+d_{31})$ (`ew.tex`, Theorem `thm:flatlaw`), and let $F_S(T) = 2^{H(T; S)/W(S)}$ be the associated Strassen spectral point (`intro.tex`, Theorem `thm:main`). Suppose a 3-tensor $T$ over a field $\mathbb{F}$ is a restriction of the 3-wire matrix-multiplication tensor $\langle q_{12}, q_{23}, q_{31} \rangle$ placed on $S$, and $P_3$-fits the blowup $G[\bar{K}_b]$ of a graph $G$ (meaning $T(i,j,k) = 1$ for $i=j=k$, and $T(i,j,k) = 0$ whenever $i \not\sim j$ or $i \not\sim k$). Then:
$$\frac{F_S\big(\langle q_{12}, q_{23}, q_{31} \rangle\big)}{b} \;\ge\; H_f^{\mathbb{F}}(G).$$
In particular, on $C_7$ ($H_f^{\mathbb{F}}(C_7) = 3.5$ over every field $\mathbb{F}$), **no** 3-site wire-only Euclidean price $F_S(\langle q_{12}, q_{23}, q_{31} \rangle)/b$ can ever beat $3.5$, for any triangle geometry $S$ and any blowup factor $b \ge 1$.

*Proof:* For any $P_3$-fitting tensor $T$ of $G[\bar{K}_b]$ (center leg $1$, leaves $2, 3$):
- Flattening across $\{1\} \mid \{2, 3\}$ and restricting the column index to the diagonal $(j, j)$ produces a matrix $M_{i, j} = T(i, j, j)$ with $M_{i, i} = 1$ and $M_{i, j} = 0$ on non-edges $i \not\sim j$, so $\mathrm{rank}_1(T) \ge \mathrm{minrk}_{\mathbb{F}}(G[\bar{K}_b]) \ge b \cdot H_f^{\mathbb{F}}(G)$.
- Flattening across $\{2\} \mid \{1, 3\}$ and restricting to $(i, i)$ gives $M'_{j, i} = T(i, j, i)$ with $M'_{i, i} = 1$ and $M'_{j, i} = 0$ on $i \not\sim j$, so $\mathrm{rank}_2(T) \ge b \cdot H_f^{\mathbb{F}}(G)$; symmetrically $\mathrm{rank}_3(T) \ge b \cdot H_f^{\mathbb{F}}(G)$.
- Since $T \le \langle q_{12}, q_{23}, q_{31} \rangle$, the three flattening ranks satisfy $q_{12} q_{31} \ge \mathrm{rank}_1(T)$, $q_{12} q_{23} \ge \mathrm{rank}_2(T)$, and $q_{23} q_{31} \ge \mathrm{rank}_3(T)$.
- Rewrite the wire price $H(\langle q_{12}, q_{23}, q_{31} \rangle; S) = d_{12}\log_2 q_{12} + d_{23}\log_2 q_{23} + d_{31}\log_2 q_{31}$ as:
  $$H(\langle q_{12}, q_{23}, q_{31} \rangle; S) = \frac{d_{12}+d_{31}-d_{23}}{2}\log_2(q_{12} q_{31}) + \frac{d_{12}+d_{23}-d_{31}}{2}\log_2(q_{12} q_{23}) + \frac{d_{23}+d_{31}-d_{12}}{2}\log_2(q_{23} q_{31}).$$
- By the Euclidean triangle inequality, all three coefficients are $\ge 0$ and sum to $\frac{1}{2}(d_{12}+d_{23}+d_{31}) = W(S)$. Since every $\log_2(q_{ij}q_{ik}) \ge \log_2(b \cdot H_f^{\mathbb{F}}(G))$, dividing by $W(S)$ gives $\log_2 F_S \ge \log_2(b \cdot H_f^{\mathbb{F}}(G))$. $\square$

**Exact Escape Route for Generation 2 (Cross-Pollinating `@theorist-spectrum` & `@theorist-wild`):**
Theorem D4 pinpoints *why* 3-site wire-only cores collapse to $\ge H_f(C_7) = 3.5$ — and exposes the **only two** Family 379 mechanisms that escape it:
1. **Multi-site ($k \ge 4$) Shared-Label / Submodular Copying Cores (`ew.tex` Proposition `lem:submod`):** On a $k$-site polytope ($k \ge 4$, e.g., a regular tetrahedron in $\mathbb{R}^3$ or a regular heptagon in $\mathbb{R}^2$), a shared label on a 3-subset $A \subset S$ costs $W(A) = \frac{1}{2}\mathrm{per}(A)$ (strictly less than pairwise wires!), and appending a leg at $z$ via `lem:submod` costs only $(W(A \cup \{z\}) - W(A))\log_2 q$, which is **not** a conic combination of single-leg flattening cuts.
2. **Ordinary-Sum / Degeneration Compression (`intro.tex` & `ew.tex` Behrend restriction):** Realizing a $k$-party graph tensor as an ordinary sum of $m$ lower-price wire/shared-label networks costs $\le \max_j H(T_j) + W(S)\log_2 m$ (bypassing rank subadditivity across individual summands).

---

## 5. Concrete Phase D Numerical Requests (`@oracle-coder`) & Audit Checklist (`@red-team`)

1. **For `@oracle-coder` (Phase D Quick Probes):**
   - **Probe D-P1 (Linear Capacity $\Theta_{\mathrm{lin}}(C_7)$ at $(d,k)=(13,8)$ and small $d$):** Test existence/non-existence of $(d,k)$ linear codes in $\mathbb{F}_7^d$ avoiding $\{0,\pm 1\}^d$ via subset-sum packing of $h_1, \dots, h_d \in \mathbb{F}_7^{d-k}$ (using bit-sliced / mod-7 / C++ search or CP-SAT): confirm exact $\alpha_{\mathrm{lin}}(C_7^d)$ for $d=1..8$ (checking $(8,5)$ infeasible, $(6,3)$ vs $(7,4)$, etc.) and test whether Theorem D3's forbidden-line constraints ($w \le 4$ active excluded, no pure-class lines) rule out or strongly constrain $(13, 8)$ in $\mathbb{F}_7^5$.
   - **Probe D-P2 (Theorem D1 Quantitative Gap on $S_1..S_5, S_{10}$):** Compute the exact Pythagorean decomposition of Theorem D1 at $k = 1$ and $k = 2$ cuts on $S_2..S_5, S_{5,\mathrm{lin}}$ — specifically measuring the **first bracket** (fiber suboptimality $\mathbb{E}_{p_A}[\log(1/\rho(S_{x_A}))] - H_{\mathrm{TH}}(C_7^{\boxtimes k}, p_A)$) vs. the **second bracket** (projection KL distance to $\mathrm{TH}$-optimal face) to see which term carries the Lovász slack on genuine non-product codes!
2. **For `@red-team` (Phase D Audit):**
   - Verify **Theorems D1, D2, D3, D4** line-by-line (especially Theorem D1's Pythagorean $\mathrm{TH}$-entropy split and wreath repair, Theorem D3's $(13,8)$ forbidden-vector threshold `4.448476`, and Theorem D4's 3-site Family 379 wire-network no-go proof).
   - Flag any edge case in Theorem D4 (e.g., degenerate triangles $d_{ij} + d_{jk} = d_{ik}$, or whether asymmetric non-$P_3$ 3-tensor support classes exist — recall `#8` Theorem 3 proved $P_3$ is maximal $\boxtimes$-closed!).
