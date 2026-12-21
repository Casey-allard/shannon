# p2_w20 — Grothendieck / $\gamma_2$ Factorization Norm Corner

**Pod:** `pod2_vrana`  
**Status:** `killed` (exact collapse to Bucket 3 / Lovász $\vartheta(G)$ and Gate 1/3 failures across all tested variants)  
**Closest Buckets:** Bucket 3 (Hilbert-Space / PSD / Orthogonal Rep), Bucket 4 (Banach-Space / Operator-Norm Extensions)

## Summary

We tested the Linial–Shraibman / Grothendieck factorization norm
$$\gamma_2(M) = \inf \{ r_2(A)\,c_2(B) : M = AB \},$$
its dual $\gamma_2^*(M)$ (which satisfies exact Kronecker multiplicativity $\gamma_2^*(M\otimes N)=\gamma_2^*(M)\gamma_2^*(N)$, unlike $\|M\|_{\infty\to 1}$ on Hadamard matrices: $\|H_2\|_{\infty\to 1}=2$ vs. $\|H_4\|_{\infty\to 1}=8 > 4$), and asymmetric $(p,q)$-$\gamma_2$ variants on fitting ($M_{ii}=1, M_{ij}=0$ on $\overline{E}$) and co-fitting ($M_{ii}=1, M_{ij}=1$ on $\overline{E}$) matrices of $\{K_2, \overline{K}_2, \overline{K}_3, \overline{K}_4, P_6, C_5, C_7, \overline{C_7}\}$ and strong products $\{C_5^{\boxtimes 2}, C_7^{\boxtimes 2}, C_7 \boxtimes \overline{C_7}\}$.

## What Is Proved (Written Proof, Verified Numerically)

1. **Theorem 1 ($\gamma_2$-Gap Collapse to Lovász $\vartheta$):** For **every** graph $G$ and **every** $c \in [0, 2)$, even when $M$ is allowed to be **asymmetric**,
   $$\phi_c(G) := \frac{1}{1 - c/2} \min \left\{ t : \exists M \text{ fitting } G,\; \gamma_2(tM - J) \le t - 1 + c \right\} \equiv \vartheta(G).$$
   - *Upper bound ($\le \vartheta(G)$):* Set $S = (1 - c/2) S_{\mathrm{Lov}}$, where $S_{\mathrm{Lov}} \succeq J$, $(S_{\mathrm{Lov}})_{ii} = \vartheta(G)$, and $(S_{\mathrm{Lov}})_{ij} = 0$ on $\overline{E}$. Since $\gamma_2(X) = \max_i X_{ii}$ for $X \succeq 0$ and $\gamma_2(J)=1$,
     $$\gamma_2(S - J) = \gamma_2\!\left((1 - c/2)(S_{\mathrm{Lov}} - J) - \tfrac{c}{2} J\right) \le (1 - c/2)(\vartheta(G) - 1) + \tfrac{c}{2} = t - 1 + c.$$
   - *Lower bound ($\ge \vartheta(G)$):* Let $B \succeq 0$ be optimal for $\vartheta(G)$ ($\operatorname{Tr}(B)=1$, $B|_E=0$, $\langle B, J\rangle = \vartheta(G)$). For any correlation matrix $X \succeq 0$ with $\operatorname{diag}(X)=\mathbf{1}$, the Schur Product Theorem implies $B \circ X$ is feasible for $\vartheta(G)$, so $\langle B, X\rangle = \mathbf{1}^T(B \circ X)\mathbf{1} \le \vartheta(G) = \langle B, J\rangle$. By SDP duality,
     $$\min\{\operatorname{Tr}(D) : D \text{ diagonal},\; D \succeq B\} = \max\{\langle B, X\rangle : X \succeq 0,\; \operatorname{diag}(X)=\mathbf{1}\} = \vartheta(G).$$
     Picking diagonal $D_w \succeq \frac{1}{4} B$ with $\operatorname{Tr}(D_w) = \vartheta(G)/4$ and setting $U = \frac{1}{2} B - D_w$, $u = v = \operatorname{diag}(D_w)$ produces a feasible dual point for $\phi_c(G)$ ($D_w + U = \frac{1}{2}B \succeq 0$, $D_w - U = 2D_w - \frac{1}{2}B \succeq 0$, $U|_E=0$, $\sum(u+v)+2\operatorname{Tr}(U)=\operatorname{Tr}(B)=1$) with objective $\vartheta(G) - 2c\operatorname{Tr}(D_w) = (1 - c/2)\vartheta(G)$.
   - *Corollary:* For every graph $G$,
     $$\vartheta(G) = \max_{\substack{B \succeq 0,\, \operatorname{Tr}(B)=1 \\ B|_E = 0}} \gamma_2^*(B) = \max_{\substack{B \succeq 0,\, \operatorname{Tr}(B)=1 \\ B|_E = 0}} \|B\|_{\infty \to 1}.$$

2. **Theorem 2 (Direct Fitting/Co-fitting $\gamma_2$ and $\gamma_2^*$ Collapses):**
   - $\min\{\gamma_2(M) : M \text{ fits } G\} = 1$ (attained at $I_n$, lower bound $|M_{ii}| \le \gamma_2(M)$).
   - $\min\{\gamma_2(M) : M_{ii}=1, M_{ij}=1 \text{ on } \overline{E}\} = 1$ (attained at $J_n$).
   - $\min\{\gamma_2^*(M) : M \text{ fits } G\} = n$ (since $\gamma_2(I_n)=1 \implies \gamma_2^*(M) \ge \langle M, I_n\rangle = n$).
   - Signed-margin $\min\{\gamma_2(M) : M_{ii}=1, M_{ij}=-1 \text{ on } \overline{E}\}$ satisfies $\gamma_2(2I_m - J_m) \le 2\gamma_2(I_m)+\gamma_2(J_m)=3$ on $\overline{K}_m$ (exact: `1.0`, `5/3`, `2.0` for $m=2,3,4$), failing Gate 1.

3. **Theorem 3 (Convex Diagonal Asymmetric $(p,q)$-$\gamma_2^*$):**
   For $\phi_{p,q}(G) := \min\{(\|u^{1/2}\|_p \|v^{1/2}\|_q)^{1/(1+1/p+1/q)} : \begin{pmatrix}D_u & A\\A^T & D_v\end{pmatrix}\succeq 0, A_{ii}=1, A_{ij}=1 \text{ on } \overline{E}\}$, convexity for $p, q \in [2,\infty]$ forces uniform $u,v$ on vertex-transitive $G$, giving $\phi_{p,q}(G) = \phi_{\infty,\infty}(G)^{1-\alpha} n^{\alpha} \ge \vartheta(G)^{1-\alpha} n^{\alpha}$ with $\alpha = \frac{1/p+1/q}{1+1/p+1/q}$. Moreover, at $p=q=2$ ($\sqrt{\gamma_2^*}$ co-fitting, dual to $\sqrt{\max\{\mathbf{1}^T B\mathbf{1}: B|_E=0, \gamma_2(B)\le 1\}}$) and at $p=q=\infty$, the co-fitting constraint fails Kronecker closure (e.g., $\sqrt{\gamma_2^*}$ gives $C_5^{\boxtimes 2} = 13.897324 > 3.343702^2 = 11.180340$; $\phi_{\infty,\infty}$ gives $C_5^{\boxtimes 2} = 7.725425 > 5.0$).

4. **Theorem 4 (Asymmetric Row/Column $(r,s)$-$\gamma_2^{\mathrm{rc}}$):**
   Let $\gamma_{(r,s)}^{\mathrm{rc}}(M) = \inf\{\max_i \|A_{i,:}\|_r \max_j \|B_{:,j}\|_s : M=AB\}$.
   - $1/r + 1/s < 1$: degenerate ($\gamma_{(r,s)}^{\mathrm{rc}}(J_m) = 0$ as inner dimension $k \to \infty$).
   - $1/r + 1/s = 1$: equals $\|M\|_\infty$ by Hölder ($\phi(\overline{K}_m)=2$, fails Gate 1).
   - $1 \le r,s \le 2$: dominates $\gamma_2$ ($\gamma_{(r,s)}^{\mathrm{rc}}(X) \ge \gamma_2(X) \implies \phi_c^{(r,s)}(G) \ge \vartheta(G)$).
   - $r < 2 < s$ with $1/r+1/s > 1$: taking $A=I_m, B=M$ gives $\gamma_{(r,s)}^{\mathrm{rc}}(M) \le \|M\|_{1\to s}$, so for any fixed $c > 0$, $\gamma_{(r,s)}^{\mathrm{rc}}(tI_m - J_m) \le ((t-1)^s + m - 1)^{1/s} \le t - 1 + c$ for $t = O((m/c)^{1/(s-1)}) = o(m)$, destroying Gate 1.

## What Is Only Numerical

- Non-convex $(p,q) \in (0,2)$ diagonal probes (tested via structured symmetry-breaking vectors + majorization-minimization weighted $\gamma_2^*$ SDPs in exploratory runs) found zero improvement below uniform (`p=q=1.0 -> 5.4577`, `p=q=1.5 -> 5.0831`, `p=1,q=inf -> 4.8191`, `p=1,q=2 -> 5.1927` on $C_7$).
- Co-fitting operator norms $\|M\|_{1\to 1}, \|M\|_{\infty\to\infty}, \|M\|_{2\to\infty}^2$ give `(K2=1, P6=5, C5=3, C7=5, Cbar7=3)`; circulant $\|M\|_{p\to p}$ probes give `C7 = 3.6598` ($p=1.5, 3.0$) and `3.9328` ($p=4.0$).
- Note that even on 4 random 10-vertex graphs where Schrijver $\vartheta'(G) < \vartheta(G)$, `phi_1(G)` matched $\vartheta(G)$ (not $\vartheta'(G)$) to $10^{-6}$, confirming the Schur Product Theorem proof without requiring $B \ge 0$.

## Executable Checks & Results

- `script.py` -> `output.json` (all families, exact Schur identity, dual checks, `vt' < vt` checks, and Bucket 4 Hadamard witness).
- `evaluate.py` + `manifest.json` -> `gate_result.json` via `checks/verify_candidate.py` (runtime `1.44s`, `exit=2`, `passed=false`):
  - **Exact mathematical values:** `phi_1(G) == vartheta(G)` identically, so Gate 1, Gate 2, and Complement Duality hold mathematically, while Gate 3 fails on both `C7` and `Cbar7`.
  - **Numerical `gate_result.json` note:** At CLARABEL `tol=1e-6` (`n>=25`) / `1e-7` (`n<25`), solver residual produced `excess = 3.5e-6..1.7e-5` on `gate1.submultiplicative.*` (`C5_sq=5.00001105`, `C7_sq=11.00693345`, `C7_x_Cbar7=7.00000366`) and a `+7.03e-9` overshoot on `Cbar7=2.1099162712` (so `gate3.Cbar7_above_vartheta` numerically registered `true` purely from `1e-7` tolerance noise while `gate3.C7_below_vartheta` failed at `3.3176672715`, margin `-6.41e-8`).

## What Was Killed

Every tested $\gamma_2$, $\gamma_2^*$, $\gamma_2$-gap, asymmetric diagonal $(p,q)$-$\gamma_2^*$, and asymmetric row/column $(r,s)$-$\gamma_2^{\mathrm{rc}}$ construction is killed as a candidate for $\Theta(C_7) < \vartheta(C_7)$: the tightest valid submultiplicative member (`phi_c`) collapses identically to $\vartheta(G)$ (Bucket 3).
