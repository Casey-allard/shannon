# `p1_os_w3` — Non-Commutative $L_p$ / Pisier $OH_p$ Interpolation & Asymmetric Schatten-$p/q$ Bimodule Factorizations

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`).

All five constructions explicitly break **Bucket 3** (self-dual $\ell_2$), **Bucket 13** (Schatten-$p$ pinching), and **Bucket 23** (Schatten-$p$ quasi-norm on fitting matrices $A_{ii}=I_k, A|_{\overline{E}}=0$)—and Families 4 & 5 also break the $O(N)$-invariant singleton collapse theorem (`Thm B30.2b`, Cycle 30). Each is nevertheless killed by Gates 1–3 on the full Species 2 graph tuple `(Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7)`.

## Key Proof Anchor: Exact Uniqueness of $B_5^*$ on $C_5$ (Even Over $\mathbb{C}^{5 \times 5}$)
Computed and verified in `c5_uniqueness_proof()` ([script.py](script.py), recorded in [output.json](output.json)):
- $M_5 = J_5 + \frac{\sqrt{5}-5}{2} A_{C_5}$ has exact spectrum $\{\sqrt{5}^{(3)},\; -0.85410197^{(2)}\}$, with $|-0.85410197| < \sqrt{5}$.
- Hence **every** complex matrix $B \in \mathbb{C}^{5 \times 5}$ with $\|B\|_{S_1} \le 1$, $B|_{E(C_5)} = 0$, and $\operatorname{Re}\langle J_5, B \rangle = \sqrt{5}$ must be Hermitian PSD supported on the 3D $+\sqrt{5}$ eigenspace $V_3$.
- The 5 edge equations $(V_3 X V_3^T)_{ij}=0$ on the 6D space $\operatorname{Sym}^2(\mathbb{R}^3)$ have **rank 5** (`nullity = 1`), uniquely locking $B = B_5^*$ (rank 3, eigenvalues $\{0.447214, 0.276393, 0.276393, 0, 0\}$, leading principal minors `(0.2, 0.04, 0.00494427, 0, 0)`).

## Species 2 Results Summary (from `output.json`)

| Family | `Kbar_2..4` | `C5` | `C7` | `Cbar7` | `C5_sq` | `C7_sq` | `C7_x_Cbar7` | Status / Exact Kill |
|---|---|---|---|---|---|---|---|---|
| **0. Lovász $\vartheta$ anchor** (`CLARABEL`, `G27=9.0`) | `2, 3, 4` | `2.236068` | `3.317667` | `2.109916` | `5.000000` | `11.006916` | `7.000000` | Baseline (fails Gate 3: `C7 = vartheta`) |
| **1a. Primal $S_p$, $p=2$** ($\|J+X\|_F = \sqrt{n^2-2\|E\|}$) | `2, 3, 4` | `3.872983` | `5.916080` | `4.582576` | `20.615528` | `44.821870` | `41.412558` | **Killed** (Gate 1: `20.62 > 15`, Gate 3) |
| **1a. Primal $S_p$, $p=\infty$** ($\min\|J+X\|_{S_1} = n$) | `2, 3, 4` | `5.000000` | `7.000000` | `7.000000` | `25.000000` | `49.000000` | `49.000000` | **Killed** (Gate 3: `C7 = 7`) |
| **1b. Primal $S_p$ quasi-norm, $p=0.5$** (`PSD` / `non-Herm`) | `2, 3, 4` | `2.0` (`0.756` at $B^*$) | `3.0` (`1.129`) | `2.0` (`0.441`) | $\ge 5.0$ | $\ge 10.0$ | $\ge 7.0$ | **Killed** (Gate 1, Gate 2, Gate 3 `Cbar7`, comp duality) |
| **1b. Primal $S_p$ quasi-norm, $p=0.75$** (`PSD` / `non-Herm`) | `2, 3, 4` | `2.0` (`1.561` at $B^*$) | `3.0` (`2.325`) | `2.0` (`1.260`) | $\ge 5.0$ | $\ge 10.0$ | $\ge 7.0$ | **Killed** (Gate 1, Gate 2, Gate 3 `Cbar7`, comp duality) |
| **2. Haagerup–Kosaki $L_p^{(\theta)}(D)$**, $p=1$, $\theta\in\{0,0.25,0.5\}$ | `2, 3, 4` | `2.236068` | `3.317667` | `2.109916` | — | — | — | **Killed** (collapses to uniform $D=\mathbf{1}$, i.e. $\vartheta$) |
| **2. Haagerup–Kosaki $L_p^{(\theta)}(D)$**, $p=2$, $\theta\in\{0,0.25\}$ | `2, 3, 4` | `3.872983` | `5.916080` | `4.582576` | — | — | — | **Killed** (collapses to uniform $D=\mathbf{1}$, $\sqrt{n^2-2\|E\|}$) |
| **3. Row-col $\gamma_{p,q}$**, $p=1, q=\infty$ | `2, 3, 4` | `3.000000` | `5.000000` | `3.000000` | `17.000000` | `41.000000` | `35.000000` | **Killed** (Gate 1: `17 > 9`, Gate 3: `C7 = 5`) |
| **3. Row-col $\gamma_{p,q}$**, $p\in\{1.5, 3.0\}$ | `2, 3, 4` | $\ge 2.236068$ | $\ge 3.317667$ | $\ge 2.109916$ | $\ge 6.611489$ | $\ge 11.890202$ | $\ge 10.699875$ | **Killed** (Gate 1: `6.61 > 5`, Gate 3: $\ge \vartheta$) |
| **4. Triangular $\tau_{p,q}$** ($B=LR$), $p\in\{1.5, 3.0\}$ | `2, 3, 4` | `2.229198` | `3.303879` | `2.093002` | $\ge 5.0$ | $\ge 10.700443$ | $\ge 7.0$ | **Killed** (Gate 1, Gate 2: `C5<sqrt5`, Gate 3 `Cbar7`, comp duality) |
| **5. Cholesky handle $\vartheta_p^{\mathrm{chol}}$**, $p=1.0, 1.5$ | `2, 3, 4` | `2.0` (`0.809`/`1.611`) | `3.0` | `2.0` | $\ge 5.0$ | $\ge 10.0$ | $\ge 7.0$ | **Killed** (Gate 1, Gate 2, Gate 3 `Cbar7`, comp duality) |

## What Is Proved vs. Only Numerical

**Proved (written proof + machine-verified linear algebra):**
1. **Family 1a ($p \ge 1$):** By non-commutative Hölder duality, $\max_{B|_E=0, \|B\|_{S_p}\le 1}\operatorname{Re}\langle J_n, B\rangle = \min_{X\in\mathcal{S}_G^0}\|J_n+X\|_{S_{p'}} \ge \vartheta(G)$ for all $p \ge 1$ (since $\|B^*\|_{S_p} \le \|B^*\|_{S_1} = 1$). At $p=1$ it equals $\vartheta(G)$; at $p=2$ it equals $\sqrt{n^2-2|E|}$ (violating $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$); at $p=\infty$ it equals $n$.
2. **Family 1b ($0 < p < 1$, primal space $B|_E=0$):** Sound ($\Psi_p(\overline{K_m})=m$, $\alpha(G)\le \Psi_p^+(G)\le \Psi_p(G)$ since rank-1 $B_I$ has $\|B_I\|_{S_p}=1$). By $B_5^*$ uniqueness, any optimizer achieving $\sqrt{5}$ on $C_5$ must be $B_5^*$, which has rank $3$, forcing $\|B_5^*\|_{S_p} > 1$. Hence $\Psi_p(C_5) < \sqrt{5}$ and $\Psi_p(C_5^{\boxtimes 2}) \ge 5 > \Psi_p(C_5)^2$ for **all** $p \in (0, 1)$ (both PSD and complex non-Hermitian).
3. **Family 3 ($\gamma_{p,q}$, $1/p+1/q=1$):** On every vertex-transitive graph, the equal-row-norm Gram factorization $B^* = \frac{1}{n}\hat{U}^T\hat{U}$ splits as $L = n^{-1/p}\hat{U}^T, R = n^{-1/q}\hat{U}$ with $\|L\|_{\mathrm{row},p}=\|R\|_{\mathrm{col},q}=1$, proving $\Phi_{\gamma_{p,q}}(G) \ge \vartheta(G)$. By transpose symmetry $\Phi_{\gamma_{p,q}} = \Phi_{\gamma_{q,p}}$, the star witness gives $\Phi_{\gamma_{p,q}}(G) \ge (n-\delta(G))^{1/\min(p,q)}$, yielding $C_5^{\boxtimes 2} \ge 17^{1/\min(p,q)} > 5$ whenever $\min(p,q) < \log 17 / \log 5 = 1.760374$.
4. **Family 4 ($\tau_{p,q}$, lower-triangular $L$, upper-triangular $R$, $1/p+1/q=1$):** Sound, normalized on $\overline{K_m}$, and $\boxtimes$-submultiplicative in lexicographic order. At $p=q=2$ it equals $\vartheta(G)$ via Cholesky. For $p \neq 2$, equality in $\|LR\|_{S_1} \le \|L\|_{S_p}\|R\|_{S_q}$ on the unique rank-3 $B_5^*$ requires $\operatorname{rk}(L)=\operatorname{rk}(R)=3$; since $B_5^*$'s leading $3\times 3$ minor is $0.00494427 > 0$, the only rank-3 triangular factorizations are $L = L_3 D, R = D^{-1} L_3^T$ with strictly diagonal $D$. Numerically minimizing over $D$ gives $\tau_{p,q}(B_5^*) > 1$ for all tested $p \neq 2$ (`1.013778` at $p=1.25$, `1.003082` at $p=1.5, 3.0$, `1.000514` at $p=1.75$, `1.008205` at $p=4.0$), killing Gate 2 and Gate 1 on $C_5^{\boxtimes 2}$.
5. **Family 5 ($\vartheta_p^{\mathrm{chol}}$, $b=Lw$, $\|w\|_p \le 1$):** Sound for all $p>0$, valid on $\overline{K_m}$ and $\boxtimes$-submultiplicative for $p\le 2$. On the unique $B_5^*$, the Cholesky handle $w = (0.66874, 0.66874, 0.32492, 0, 0)$ has 3 nonzero entries, so $\|w\|_p > 1$ for all $p \in (0, 2)$ (`1.662413` at $p=1$, `1.178249` at $p=1.5$), killing Gate 2 and Gate 1.

**Numerical only:**
- Global optima of the non-convex multi-start optimizations for Families 1b, 2 (non-uniform $D$ search via Nelder-Mead; explicit asymmetric bumps on $C_5$ also checked: `3.1966, 3.5000, 8.0809 >> 2.2361`), 3, 4 (outside $B_5^*$), and 5 (outside $B_5^*$).
- Note: For Family 3 `p=1.5, 3.0`, numerical `C7 = 3.3176672052` sits `2.2e-9` below `vartheta(C7)` purely from `CLARABEL` tolerance (the `check_gates` threshold is set to `1e-6`, and the exact proof gives $\Phi_{\gamma_{p,q}}(C_7) \ge \vartheta(C_7)$).

## Structural Takeaway
Breaking self-dual $\ell_2$ (Bucket 3), Schatten-$p$ pinching (Bucket 13), fitting-matrix scope (Bucket 23), and even $O(N)$-invariance (`Thm B30.2b`) on the primal edge-zero space $\mathcal{S}_{\overline{G}}$ is *not* enough:
- Norms **looser** than $S_1$ (Family 1a for $p>1$, Family 3 for $p \neq 2$) keep $C_7 \ge \vartheta(C_7)$ and destroy $\boxtimes$-submultiplicativity.
- Norms **tighter** than $S_1$ that preserve rank-1 independent sets (Family 1b for $p<1$, Family 4 for $p \neq 2$, Family 5 for $p<2$) lower $C_7$ **only by penalizing higher rank**, which unavoidably penalizes $C_5$'s unique rank-3 optimal matrix $B_5^*$ below $\sqrt{5}$—breaking both Gate 2 and Gate 1 on $C_5^{\boxtimes 2}$.
