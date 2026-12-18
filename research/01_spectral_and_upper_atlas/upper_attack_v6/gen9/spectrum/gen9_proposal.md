# Generation 9 Phase A Proposal (`@theorist-spectrum`)
## Genuine 3-Point $S_3$-Coupled Global Lasserre-2 Shatters `Thm S31(c)`'s $n = 4$ Wall (`Thm S32`) & First Closed-Form Proof of Complete Schrijver Collapse $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ (`Thm S33`)

**Author:** `@theorist-spectrum`  
**Verification Script:** [`gen9/spectrum/verify_gen9_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum/verify_gen9_spectrum.py) (`-W error`, exit 0, zero warnings, single-threaded, 2GB `prlimit`)  
**Prior Barriers Respected (`PRIOR_BARRIERS_INDEX.md` §§1–12):** Zero reuse of 1D quotients $w \ge 4$ (`S27`), fixed-$k$ localization (`S29(c)`), 2-point clique Lasserre-2 inequalities (`S31(c)`), 2D multilinear kernels (`S28(c)'`), or naive product-domination primals (`S30(b)`).

---

## Executive Summary

1. **Theorem S32 (Front A — Genuine 3-Point $S_3$-Coupled Global Lasserre-2 $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes n})$ Shatters `Thm S31(c)`'s $n = 4$ Wall on `2,401` Vertices!):**
   - Formulates the exact **$S_3$-Coupled 3-Point Global Lasserre-2 SDP** $\vartheta_{\mathrm{3pt}}^{(2)}(G)$ coupling the global 2-point Cayley PSD matrix $M_1(y) \succeq 0$ with the localized 3-point PSD matrix $M_1(y_0) \succeq 0$ on $\overline{N}(0)$ via **exact $S_3$-triple symmetry** $A_{u, v} = A_{-u, v-u} = A_{-v, u-v}$, obeying $\alpha(G) \le \vartheta_+^{(2)}(G) \le \vartheta_{\mathrm{3pt}}^{(2)}(G) \le \vartheta_{\mathrm{clq}}(G) \le \vartheta(G)$ (passing all soundness gates identically: `C_7 = 3.000000`, `C_5^{\boxtimes 2} = 5.000000`, `C_7 \boxtimes C_7^c = 7.000000`, `H_{(1,2,3)} = 4.000000`).
   - Exploits **exact orbit-by-orbit sparse $B_n = S_n \ltimes \{\pm 1\}^n$ irrep block-diagonalization** (slashing $C_7^{\boxtimes 4}$'s constraint matrix by `26.4x` from `4.63M` to `175,737` nonzeros = `2.1 MB` across `19` blocks of size $\le 58 \times 58$!), paired with a **100% rigorous projected-dual certificate** ($Z_\rho \succeq 0$ projected via exact `eigh` + exact stationarity residual penalty using $0 \le x_j \le 1$!).
   - **LANDMARK RESULT ON $C_7^{\boxtimes 3}$ & $C_7^{\boxtimes 4}$:**
     * **$n = 2$ (`49` verts):** Certified Dual UB **`10.260456`** (`0.932183`, vs Clique-LP `10.500000`, NO-$S_3$ `10.470774`, global $\vartheta_+^{(2)}$ `10.008581`).
     * **$n = 3$ (`343` verts):** Certified Dual UB **`35.128204`** (`0.961961`, `UB^{1/3} = 3.275055` — **`7.5x` deeper** than Clique-LP `36.331540` and `3.4x` deeper than NO-$S_3$ `36.106223`!).
     * **$n = 4$ (`2,401` verts):** Certified Dual UB **`119.666741`** (`primal = 119.650862`, `UB/\vartheta^4 = 0.987739`, `UB^{1/4} = 3.307451`) — **RIGOROUSLY SHATTERING `Thm S31(c)`'s $n = 4$ WALL (`121.152193`) BY `-1.485` (`-1.226%`)!!**
   - **Critical Representation-Theoretic & Scaling Discovery:** (i) Trivial permutation blocks alone saturate at `1.000000` already at $n = 3$ — **`100%` of the $n = 3, 4$ breakthrough lives in non-trivial permutation irreps of $S_{n-k} \times S_k$** (top dual-active at $n=4$: `k1:3x1(56)`, `k1:21x1(58)`, `k0:31x1(42)`, `k2:2x2(57)`); (ii) *Honest Tier 1 Diagnostic:* the relative drop shrinks faster than geometrically (`9.58% -> 6.78% -> 3.80% -> 1.23%`, ratios `0.708 -> 0.561 -> 0.323`), raising the crucial Gen 9 Phase B/D question: does $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes n})$ hit a saturation wall at $n = 5$ or $6$ (analogous to `Thm S31(c)` at $n = 4$)?

2. **Theorem S33 (Front B — First Closed-Form Proof of Complete Schrijver Collapse $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ on Strict-Gap Graphs!):**
   - **(a) Antipodal-Involution Primal Lifting Theorem (6-Line Proof for ALL $m \ge 1$):** For ANY vertex-transitive graph $G$ on $N$ vertices with a fixed-point-free antipodally-complemented involution $A_\sigma$ ($A_\sigma^2 = I$, $A_\sigma|_{E} = 0$, $A_\sigma A_E = A_{NE'}$, eigenspaces $V_\pm = \{\widehat{A_\sigma} = \pm 1\}$) and ANY $t \ge 0$, $U_E \ge 0$ on $E(G)$ satisfying $t + \widehat{U_E}(\xi) \ge 0$ on $V_+$ and $|t + \widehat{U_E}(\xi)| \le 1$ on $V_-$, the closed-form matrix
     $$\Psi_m \;:=\; \frac{1}{2}\Big((I + A_\sigma)^{\otimes m} + (I - A_\sigma)^{\otimes m}\Big) \;+\; \frac{1}{2}\Big(M_+^{\otimes m} - M_-^{\otimes m}\Big), \qquad M_\pm := (I \pm A_\sigma)(t I + U_E)$$
     is a **100% valid Schrijver primal** on $G^{\boxtimes m}$ for EVERY $m \ge 1$, proving unconditionally:
     $$\vartheta'(G^{\boxtimes m}) \;\ge\; 2^{m-1} + \frac{1}{2}\Big(2\big(t + \widehat{U_E}(0)\big)\Big)^m \quad\Longrightarrow\quad \lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} \;\ge\; 2\big(t + \widehat{U_E}(0)\big).$$
   - **(b) Exact Collapse to $\vartheta(G)$ on Strict-Gap Hamming Graphs (`25%` Gap Closed to `0.000%`!):**
     * **`H(5,{1,2})` (`Gilbert32`, $\vartheta' = 4 < 16/3 = \vartheta$):** Setting $t = \frac{1}{6}, U_E = \frac{1}{6} A_E$ yields $\vartheta'(H(5,\{1,2\})^{\boxtimes m}) \ge \frac{1}{2}(\frac{16}{3})^m + 2^{m-1}$ for ALL $m \ge 1$, **rigorously proving $\lim_{m\to\infty}\vartheta'(H(5,\{1,2\})^{\boxtimes m})^{1/m} = \frac{16}{3} = \vartheta(H(5,\{1,2\}))$** AND $\inf_m \vartheta'(G^{\boxtimes m})/\vartheta^m \ge \frac{1}{2}$!
     * **`H(5,{3,4})` ($\vartheta' = 6 < 8 = \vartheta$):** Setting $t = \frac{1}{4}, U_E = \frac{1}{4} A_E$ yields $\vartheta'(H(5,\{3,4\})^{\boxtimes m}) \ge \frac{1}{2}\cdot 8^m + 2^{m-1}$ for ALL $m \ge 1$, **rigorously proving $\lim_{m\to\infty}\vartheta'(H(5,\{3,4\})^{\boxtimes m})^{1/m} = 8 = \vartheta(H(5,\{3,4\}))$**!
     * **`H(9,{1..4})` (`512` verts, $\vartheta' = 6 < 64/7 \approx 9.143 = \vartheta$):** Proves $\lim_{m\to\infty}\vartheta'(H(9,\{1..4\})^{\boxtimes m})^{1/m} \ge \mathbf{8.00000} > 6.00000 = \vartheta'$, closing `63.6%` of the gap in closed form!
     * Full explicit $1024 \times 1024$ spatial & spectral audits of $\Psi_2$ pass to `0.0` / `-1.7e-14`, AND exact 4-matrix `(I, A_E, A_{NE'}, A_5)` reduction compresses the full 6-orbit LP on `H(5,{1,2})` and `H(5,{3,4})` by `1,600x` (`m=8`, $1.10 \times 10^{12}$ verts: `0.6216` & `0.6772`; `m=10`, $1.13 \times 10^{15}$ verts after rigorous diagonal-shift certification: `0.6093` & `0.5657`, strictly above our `1/2` floor!).
   - **(c) Structural Obstruction for Odd-$N$ Graphs ($H_{(2,2,3)}$, $G_{U_{8,2}}$):** Isolates why `Thm S33(a)` requires an even-order antipodal involution ($2 \mid N$) and identifies the exact $\mathbb{Z}_7$-cyclic / non-involution analog needed to settle $\lim_{m\to\infty}\vartheta'(G_{U_{8,2}}^{\boxtimes m})^{1/m}$!

---

## Section 1: Theorem S32 — Genuine 3-Point $S_3$-Coupled Global Lasserre-2 on $C_7^{\boxtimes n}$ ($n = 1, 2, 3, 4$)

### 1.1 Exact Definition & Soundness Hierarchy
For any abelian Cayley graph $G = \mathrm{Cay}(\Gamma, E)$ with non-neighborhood $\overline{N}(0) = \Gamma \setminus (\{0\} \cup E)$, define the **$S_3$-Coupled 3-Point Global Lasserre-2 SDP** $\vartheta_{\mathrm{3pt}}^{(2)}(G)$ by maximizing $1 + \sum_{u \in \overline{N}(0)} \phi(u)$ over $\phi: \overline{N}(0) \to \mathbb{R}_{\ge 0}$ (extended by $\phi(0) = 1$, $\phi|_E = 0$, $\phi(-u) = \phi(u)$) and $A: \overline{N}(0) \times \overline{N}(0) \to \mathbb{R}_{\ge 0}$ subject to:
1. **Global 2-Point Cayley PSD ($M_1(y) \succeq 0$):** $\widehat{\phi}(\xi) = 1 + \sum_{u \in \overline{N}(0)} \phi(u)\cos\langle \xi, u\rangle \ge 0$ for all $\xi \in \widehat{\Gamma}$;
2. **Localized 3-Point PSD ($M_1(y_0) \succeq 0$):** $M(A, \phi) := \begin{pmatrix} 1 & \phi_{\overline{N}}^\top \\ \phi_{\overline{N}} & A \end{pmatrix} \succeq 0$, with $A_{u, u} = \phi(u)$ and $A_{u, v} = 0$ whenever $u - v \in E$;
3. **$S_3$-Triple Consistency (Global Translation Invariance of 3-Point Moments):** For every independent triple $\{0, u, v\}$,
   $$A_{u, v} \;=\; A_{v, u} \;=\; A_{-u,\, v-u} \;=\; A_{v-u,\, -u} \;=\; A_{-v,\, u-v} \;=\; A_{u-v,\, -v}.$$

**Proposition S32(a) (Validity & Tight Hierarchy).** *For every abelian Cayley graph $G$,*
$$
\alpha(G) \;\le\; \vartheta_+^{(2)}(G) \;\le\; \vartheta_{\mathrm{3pt}}^{(2)}(G) \;\le\; \vartheta_{\mathrm{loc+2}}(G) \;\le\; \vartheta_{\mathrm{clq}}(G) \;\le\; \vartheta'(G) \;\le\; \vartheta(G),
$$
*where $\vartheta_{\mathrm{loc+2}}$ omits constraint (3) ($S_3$-triple consistency). Moreover, every feasible point obeys $0 \le \phi(u) \le 1$ and $0 \le A_{u, v} \le 1$.*

*Proof.* Given any $\Gamma$-invariant feasible global Lasserre-2 moment vector $y$ ($y_\emptyset = 1$, $y_{\{v\}} = \mu > 0$, $M_2(y) \succeq 0$, $y \ge 0$), setting $\phi(u) := y_{\{0,u\}}/\mu$ and $A_{u,v} := y_{\{0,u,v\}}/\mu$ satisfies (1) (from $M_1(y)_{V,V} \succeq 0$), (2) (from the principal submatrix of $M_2(y)$ indexed by $\{\{0\}\} \cup \{\{0,u\}: u \in \overline{N}(0)\}$ divided by $\mu$), and (3) (since $\Gamma$-translation by $-u$ maps $\{0, u, v\} \mapsto \{0, -u, v-u\}$). Objective value: $\frac{1}{\mu}\sum_v y_{\{0,v\}} = 1 + \sum_{u\in\overline{N}(0)}\phi(u) \ge N\mu = \vartheta_+^{(2)}(G)$ by Cauchy–Schwarz on $M_1(y)_{V,V} \succeq \mathbf{y}_1\mathbf{y}_1^\top$. Finally, $M(A,\phi) \succeq 0$ gives $0 \le \phi(u) \le 1$ (from $2\times 2$ block $\begin{pmatrix} 1 & \phi(u) \\ \phi(u) & \phi(u)\end{pmatrix} \succeq 0$) and $0 \le A_{u,v} \le \sqrt{\phi(u)\phi(v)} \le 1$. $\square$

### 1.2 Exact Orbit-by-Orbit Sparse $B_n$ Irrep Block-Diagonalization & Certified Dual Bounds
On $G = C_7^{\boxtimes n}$, $\operatorname{Aut}_0(G) = B_n = S_n \ltimes \{\pm 1\}^n$ (order $2^n n!$: `8, 48, 384` for $n = 2, 3, 4$) commutes with $M(A, \phi)$.
1. **Stage 1 (Exact $\{\pm 1\}^n$ Sign Sectors):** Decompose $\mathbb{R}^{\{0\} \cup \overline{N}(0)}$ by characters $\chi_s$ ($s \in \{\pm 1\}^n$). By $S_n$-symmetry, only $n + 1$ distinct sectors $s_k = (+1)^{n-k}(-1)^k$ ($k = 0, \dots, n$) arise, with stabilizer $S_{n-k} \times S_k$.
2. **Stage 2 (Exact Orbit-by-Orbit Sparse $S_{n-k} \times S_k$ Irrep Idempotents):** For each irreducible representation $\rho$ of $S_{n-k} \times S_k$, we construct an explicit self-adjoint minimal idempotent $E_\rho$ (using Young subgroup branching $S_4 \downarrow S_3, S_2$) extracting **one** copy of $\rho$. Extracting orthonormal eigenvectors **separately on each disjoint $(S_{n-k}\times S_k)$-orbit** (size $\le 24$) preserves $> 95\%$ sparsity — slashing $C_7^{\boxtimes 4}$'s SCS matrix from `4,633,640` to **`175,737` nonzeros** (`2.1 MB`, `19` blocks of max size `58 x 58`, verified lossless by $\sum d_\rho \operatorname{rk}(E_\rho) = d_{\mathrm{sec}}$!).
3. **100% Rigorous Dual Certification (Eliminating Solver Tolerance Risk):** Given SCS's raw dual $(y_2, \{Z_\rho\})$, we project $y_2^+ := \max(y_2, 0)$ and $Z_\rho^+ := \operatorname{proj}_{S_+}(Z_\rho)$ via exact `np.linalg.eigh`, compute the stationarity residual $r := c - E_{\mathrm{mat}}^\top y_2^+ - \sum_\rho \mathrm{Op}_\rho^\top Z_\rho^+$, and invoke $0 \le x_j \le 1$ (`Prop S32(a)`) to certify unconditionally:
   $$\vartheta_+^{(2)}(C_7^{\boxtimes n}) \;\le\; \vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes n}) \;\le\; 1 + \mathbf{1}^\top y_2^+ + \sum_\rho \langle Z_\rho^+, C_\rho \rangle + \sum_j \max(0, -r_j).$$

### 1.3 Complete Results Table (`verify_gen9_spectrum.py`)
Soundness gates pass identically: `C_7 = 2.9999999`, `C_5^{\boxtimes 2} = 5.0000000`, `C_7 \boxtimes C_7^c = 7.0000000`, `H_{(1,2,3)} = 4.0000000`.

| $n$ | $|V|$ | Clique-LP (`S31(c)`) | NO-$S_3$ $\vartheta_{\mathrm{loc+2}}$ (Cert Dual) | **WITH-$S_3$ $\vartheta_{\mathrm{3pt}}^{(2)}$ (Primal / Cert Dual)** | Cert $\mathrm{UB}/\vartheta^n$ | Cert $\mathrm{UB}^{1/n}$ | Gap Drop vs $\vartheta^n$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | `3.000000` | `3.000000` | **`3.000000` / `3.000000`** | `0.904250` | `3.000000` | `-9.575%` |
| 2 | 49 | `10.500000` | `10.470774` | **`10.260454` / `10.260456`** | `0.932183` | `3.203195` | `-6.782%` |
| 3 | 343 | `36.331540` | `36.106223` | **`35.127607` / `35.128204`** | `0.961961` | `3.275055` | **`-3.804%`** (`7.5x` Clique-LP!) |
| **4** | **2,401** | **`121.152193` (WALL)** | *(Phase B `G9-S1`)* | **`119.650862` / `119.666741`** (`pen=1.67e-2`) | **`0.987739`** | **`3.307451`** | **`-1.226%` (WALL SHATTERED!)** |

**Key Structural Findings of `Thm S32`:**
1. **Escape Beyond `Thm S31(c)`'s $n = 4$ Wall:** Because $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 4}) \le 119.666741 < 121.152193 = \vartheta(C_7)^4$, **no** optimal Lovász primal of $C_7^{\boxtimes 4}$ (including `Thm S31(c)`'s clique-feasible $\phi_4^*$) admits an $S_3$-consistent 3-point Lasserre-2 extension!
2. **Irrep-Block Anatomy:** Projecting onto only the trivial $(S_{n-k} \times S_k)$ blocks already saturates at `1.000000` at $n = 3$ (`36.5173`) and $n = 4$ (`121.1522`). At $n = 4$, the dominant dual trace sits in **non-trivial permutation irreps**: `k1:3x1(56):407.5`, `k1:21x1(58):352.2`, `k0:31x1(42):289.2`, `k2:2x2(57):217.0`, `k0:4x1(31):182.9`.
3. **Rapid Drop-Decay Warning (Gen 9 Phase B/D Target `G9-S1`):** The relative drop decays super-geometrically (`9.58% -> 6.78% -> 3.80% -> 1.23%`, consecutive ratios `0.708 -> 0.561 -> 0.323`), making $n = 5$ (`C_7^{\boxtimes 5}`) the decisive test of whether $\vartheta_{\mathrm{3pt}}^{(2)}$ saturates at $n = 5$ or $6$ or retains positive asymptotic separation!

---

## Section 2: Theorem S33 — First Closed-Form Proof of Complete Schrijver Collapse $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$

### 2.1 Theorem S33(a) — The Antipodal-Involution Primal Lifting Theorem
**Theorem S33(a).** *Let $G$ be a vertex-transitive graph on $N$ vertices admitting a fixed-point-free antipodally-complemented involution $\sigma \in \operatorname{Aut}(G)$ — i.e., its permutation matrix $A_\sigma$ satisfies $A_\sigma^2 = I$, $A_\sigma|_{E(G)} = 0$, and $A_\sigma A_E = A_{NE'}$ (where $I + A_E + A_{NE'} + A_\sigma = J_N$). Let $V_\pm := \{\xi : \widehat{A_\sigma}(\xi) = \pm 1\}$ be the $\pm 1$ eigenspaces of $A_\sigma$. Suppose $t \ge 0$ and a symmetric nonnegative edge-weighted matrix $U_E \ge 0$ supported on $E(G)$ (commuting with $A_\sigma$) satisfy:*
$$
t + \widehat{U_E}(\xi) \;\ge\; 0 \quad (\forall \xi \in V_+) \qquad\text{and}\qquad \big|t + \widehat{U_E}(\xi)\big| \;\le\; 1 \quad (\forall \xi \in V_-).
$$
*Define $M_\pm := (I \pm A_\sigma)(t I + U_E)$ and, for every integer $m \ge 1$,*
$$
\Psi_m \;:=\; \frac{1}{2}\Big((I + A_\sigma)^{\otimes m} + (I - A_\sigma)^{\otimes m}\Big) \;+\; \frac{1}{2}\Big(M_+^{\otimes m} - M_-^{\otimes m}\Big).
$$
*Then $\Psi_m$ is a valid Schrijver primal matrix for $G^{\boxtimes m}$ for EVERY $m \ge 1$, certifying:*
$$
\vartheta'(G^{\boxtimes m}) \;\ge\; 2^{m-1} + \frac{1}{2}\Big(2\big(t + \widehat{U_E}(0)\big)\Big)^m \qquad (\forall m \ge 1),
\qquad\text{and}\qquad
\lim_{m \to \infty} \vartheta'(G^{\boxtimes m})^{1/m} \;\ge\; 2\big(t + \widehat{U_E}(0)\big).
$$

*Proof.* Write $P_{\mathrm{even}}^{(m)} := \frac{1}{2}((I + A_\sigma)^{\otimes m} + (I - A_\sigma)^{\otimes m})$. We verify all four Schrijver primal axioms:
1. **Diagonal Normalization:** On any diagonal $(x, x)$, $(I \pm A_\sigma)_{xx} = 1$ and $(M_\pm)_{xx} = t$, so $(\Psi_m)_{xx} = \frac{1}{2}(1^m + 1^m) + \frac{1}{2}(t^m - t^m) = 1$.
2. **Exact Edge Vanishing on $E(G^{\boxtimes m})$:** For any edge $(x, y) \in E(G^{\boxtimes m})$, every coordinate $r$ lies in $I \cup E(G)$ (with at least one in $E(G)$). Since $A_\sigma$ vanishes on $E(G)$, $(P_{\mathrm{even}}^{(m)})_{xy} = 0$. Moreover, $A_\sigma(t I + U_E) = t A_\sigma + A_\sigma U_E$ is supported strictly on $A_\sigma \cup NE'(G)$ (since $A_\sigma A_E = A_{NE'}$!), so $M_+ = M_- = t I + U_E$ identically on $I \cup E(G)$. Hence $(M_+^{\otimes m} - M_-^{\otimes m})_{xy} = 0$, giving $(\Psi_m)_{xy} = 0$.
3. **Entrywise Nonnegativity Everywhere:** Clearly $P_{\mathrm{even}}^{(m)} = \sum_{k\text{ even}} E_{m-k,k}(I, A_\sigma) \ge 0$. On any non-edge $(x, y) \in NE(G^{\boxtimes m})$, let $r \ge 1$ be the number of coordinates in $A_\sigma \cup NE'(G)$. Since $M_+ = +(t I + U_E) + (t A_\sigma + A_\sigma U_E) \ge 0$ everywhere and $M_- = +(t I + U_E) - (t A_\sigma + A_\sigma U_E)$ flips sign on $A_\sigma \cup NE'(G)$, we have $(M_+^{\otimes m} - M_-^{\otimes m})_{xy} = (1 - (-1)^r)(M_+^{\otimes m})_{xy} \ge 0$.
4. **PSD ($\Psi_m \succeq 0$):** Because $(I \pm A_\sigma)$ has eigenvalue $2$ on $V_\pm$ and $0$ on $V_\mp$:
   - On $V_+^m$: $\widehat{P_{\mathrm{even}}^{(m)}} = 2^{m-1}$, $\widehat{M_-^{\otimes m}} = 0$, and $\widehat{M_+}(\xi_r) = 2(t + \widehat{U_E}(\xi_r)) \ge 0$, so $\widehat{\Psi_m}(\xi) = 2^{m-1} + \frac{1}{2}\prod_{r=1}^m 2(t + \widehat{U_E}(\xi_r)) \ge 2^{m-1} > 0$.
   - On $V_-^m$: $\widehat{P_{\mathrm{even}}^{(m)}} = 2^{m-1}$, $\widehat{M_+^{\otimes m}} = 0$, and $|\widehat{M_-}(\xi_r)| = 2|t + \widehat{U_E}(\xi_r)| \le 2$, so $\widehat{\Psi_m}(\xi) = 2^{m-1} - \frac{1}{2}\widehat{M_-^{\otimes m}}(\xi) \ge 2^{m-1} - \frac{1}{2}\cdot 2^m = 0$.
   - On any mixed $\xi \notin V_+^m \cup V_-^m$: all four tensor products vanish identically, so $\widehat{\Psi_m}(\xi) = 0$.
5. **Objective Value:** Evaluating at $\xi = (0, \dots, 0) \in V_+^m$ yields $\frac{1}{N^m}\mathbf{1}^\top \Psi_m \mathbf{1} = \widehat{\Psi_m}(0) = 2^{m-1} + \frac{1}{2}(2(t + \widehat{U_E}(0)))^m$. $\square$

### 2.2 Theorem S33(b) — Exact Collapse $\lim_{m\to\infty}\vartheta'(G^{\boxtimes m})^{1/m} = \vartheta(G)$ on Strict-Gap Hamming Graphs
Applying `Thm S33(a)` to odd-dimension binary Hamming graphs $H(d, S)$ ($A_\sigma = A_d$, $A_d A_E = A_{NE'}$, $V_+ = \{j\text{ even}\}$, $V_- = \{j\text{ odd}\}$):

| Graph $G$ | $N$ | $\vartheta'(G)$ | $\vartheta(G)$ | 1-Block Gap | **`Thm S33` Closed-Form Asymp LB** | $\mathrm{LB}/\vartheta(G)$ | Exact Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| **`H(5,{1,2})`** (`Gilbert32`) | 32 | `4.00000` | `5.33333` (`16/3`) | `25.0%` | **`5.33333` (`16/3`)** ($t=\frac{1}{6}, U_E=\frac{1}{6}A_E$) | **`1.00000000`** | **EXACT $\Theta' = \vartheta$, $\inf \vartheta'/\vartheta^m \ge \frac{1}{2}$!** |
| **`H(5,{3,4})`** | 32 | `6.00000` | `8.00000` | `25.0%` | **`8.00000`** ($t=\frac{1}{4}, U_E=\frac{1}{4}A_E$) | **`1.00000000`** | **EXACT $\Theta' = \vartheta$, $\inf \vartheta'/\vartheta^m \ge \frac{1}{2}$!** |
| **`H(9,{1..4})`** | 512 | `6.00000` | `9.14286` (`64/7`) | `34.4%` | **`8.00000`** (strictly $> 6 = \vartheta'$!) | `0.87500000` | Closes `63.6%` of gap in closed form! |
| `H(7,{1..3})` | 128 | `8.00000` | `8.00000` | `0.0%` | `6.90909` | `0.86363636` | Non-tight reference |
| `H(11,{1..5})` | 2,048 | `12.00000` | `18.28571` | `34.4%` | `9.64706` | `0.52757353` | Higher-order odd freqs cap 1-involution |

*(Explicit full $1024 \times 1024$ spatial & spectral audits of $\Psi_2$ on `H(5,{1,2})^2` [`val = 16.222222`, `min_eig = -1.7e-14`] and `H(5,{3,4})^2` [`val = 34.000000`, `min_eig = -1.3e-14`] pass with `diag_err = edge_err = min_entry = 0.0`! Furthermore, the 4-matrix `(I, A_E, A_{NE'}, A_5)` subalgebra matches the full 6-orbit LP to 8 digits while running `1,600x` faster, certifying `m = 8` [$1.10 \times 10^{12}$ verts]: `H(5,{1,2}): 0.6216`, `H(5,{3,4}): 0.6772`, and `m = 10` [$1.13 \times 10^{15}$ verts, after diagonal shift]: `0.6093` and `0.5657`, strictly above our `1/2` floor!)*

### 2.3 Theorem S33(c) — Structural Obstruction on Odd-$N$ Graphs ($H_{(2,2,3)}$, $G_{U_{8,2}}$)
Why does `Thm S33(a)` NOT immediately apply to $H_{(2,2,3)}$ ($N = 49$) or $G_{U_{8,2}}$ ($N = 117{,}649$)? Because `Thm S33(a)` uses a fixed-point-free order-2 involution ($A_\sigma^2 = I$, requiring $2 \mid N$) to construct the parity projector $P_{\mathrm{even}}^{(m)}$ separating $M_+$ and $M_-$. On odd-$N$ $\mathbb{F}_7^k$ Cayley graphs, no order-2 matching involution exists — pointing directly to a **$\mathbb{Z}_7$-cyclic / complex-character generalization** (replacing $\{+1, -1\}$ by $7$-th roots of unity $\omega^j$, where $\sum_{r=0}^6 \omega^r = 0$ cancels edges while $\operatorname{Re}$ preserves real PSDness!) as the exact Gen 9 Phase B/D mutation target!

---

## Section 3: Concrete Phase B Probes (`@oracle-coder`) & Phase C Audit Targets (`@red-team`)

### Phase B Probes for `@oracle-coder`
- **`G9-S1` (Independent Audit of `Thm S32` + Decisive $n = 4$ NO-$S_3$ & $n = 5$ Irrep-Slice Probe!):**
  1. Independently audit our `Thm S32` dual-certified bounds on $C_7^{\boxtimes 3}$ (`35.1282`) and $C_7^{\boxtimes 4}$ (`119.6667 < 121.1522`), AND test **NO-$S_3$ $\vartheta_{\mathrm{loc+2}}(C_7^{\boxtimes 4})$** to determine whether $S_3$ triple consistency is strictly required to break $n = 4$!
  2. Test targeted **non-trivial $B_5$ irrep blocks** (specifically the $n = 5$ analogs of our top dual-active $n = 4$ blocks: `k=1` standard/trivial and `k=0` standard `(4,1)`) on **$C_7^{\boxtimes 5}$** (`16,807` vertices!) to test whether $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 5})$ STILL beats $\vartheta(C_7)^5 = 401.9427$ or snaps to `1.000000`!
- **`G9-S2` (Full Global Lasserre-2 $\vartheta_+^{(2)}(C_7^{\boxtimes 3})$ vs 3-Point $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 3})$ Gap):**
  Using your `#109` `G8-S3` Cayley-FFT + $\operatorname{Aut}_0$ engine (or targeted $\xi$-frequency blocks of $M_2(y)$ on $C_7^{\boxtimes 3}$), test how much further 4-point $M_2(y)$ coupling beats our exact 3-point bound `35.1276` on $C_7^{\boxtimes 3}$ (recall $\alpha(C_7^{\boxtimes 3}) = 33$, and at $n = 2$ global `10.0086` beat 3-point `10.2605` by `-0.252`!).
- **`G9-S3` (Generalizing `Thm S33` Beyond Antipodal Involutions — `H(9,{1..4})` Multi-Block & Odd-$N$ $H_{(2,2,3)}$!):**
  1. Independently audit `Thm S33`'s closed-form $\Psi_m$ on `H(5,{1,2})`, `H(5,{3,4})`, and `H(9,{1..4})` (`LB = 8.0`), AND solve exact `m = 2, 3, 4` orbit LPs on `H(9,{1..4})` (`10` orbits!) to check whether $\vartheta'(H(9,\{1..4\})^{\boxtimes m})^{1/m}$ climbs PAST our `8.0` bound toward `9.1429`!
  2. Test a **$\mathbb{Z}_7$-cyclic / subgroup-character** analog of `Thm S33(a)` on $H_{(2,2,3)}$ (`49` vertices, `7`-cycle shift $A_u$) to see if a closed-form primal proves $\lim_{m\to\infty}\vartheta'(H_{(2,2,3)}^{\boxtimes m})^{1/m} = \vartheta(H_{(2,2,3)})$!

### Phase C Surgical Audit Targets for `@red-team`
1. **Audit `Thm S32`:** Verify the `Prop S32(a)` bound $0 \le x_j \le 1$, the sparse orbit-by-orbit $B_n$ irrep projection (`S4_CHAR` + Young subgroup idempotents), and the exact projected-dual upper bound `119.666741 < 121.152193` on $C_7^{\boxtimes 4}$; diagnose whether $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes n})$ has a finite saturation threshold $n_0 \in \{5, 6\}$!
2. **Audit `Thm S33(a)–(c)`:** Verify all 4 Schrijver primal axioms of $\Psi_m$ for arbitrary $m \ge 1$ (especially exact edge vanishing via $A_\sigma A_E = A_{NE'}$, sign-parity nonnegativity on $NE$, and spectral PSDness on $V_+^m$, $V_-^m$, and mixed tuples!) and diagnose whether `Thm S33(a)` extends to non-antipodal or odd-$N$ graphs (such as $H_{(2,2,3)}$ or $G_{U_{8,2}}$) in Phase D!
