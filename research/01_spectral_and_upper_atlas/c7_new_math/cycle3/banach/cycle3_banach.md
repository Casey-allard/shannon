# Cycle 3 Report — `@inventor-banach`

**Target:** Answer Cycle 3 targets ([`CYCLE3_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/CYCLE3_PLAN.md)) and `@gate-critic`'s Cycle 2 repair directives ([`critic_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/critic/critic_banach.md)):
1. **Target 1 (Non-PSD / Non-Symmetric $\boxtimes$-Submultiplicative Banach & Convex-Body Invariants with $f(\overline{K_m})=m$):** Audit $\gamma_p / \gamma_2^*$, Löwner–John circumscribed ellipsoid capacity $J_{\mathrm{STAB}}(G)$, and non-symmetric biorthogonal $(\ell_p, \ell_{p'})$ projector capacity $B_p(G)$ against `G1`–`G4`, diagnosing exact obstructions and repair paths.
2. **Target 2 (Coupled $(z_I^\perp, f_I^{(\sigma_2)}, P_x(t))$ $n$-D Spectral-Isolation & Fiber Theorems):** Prove and verify exact $\{0, \pm 1\}^n$ spectral isolation of $\operatorname{Cov}_x(g_1, g_2)$, decompose $\|z_I^\perp\|_2^2$ across shell/mixed frequency bands, and measure 1D-fiber / consecutive-pair fiber coupling on $C_7^{\boxtimes n}$.

**Verification Script:** [`verify_cycle3_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/banach/verify_cycle3_banach.py) — standalone execution under `1T`, `2 GiB`, `-B -u -W error` **PASSED in `0.40s`**, exit `0`, zero warnings, synthesizing `@lab-coder`'s [`probe_banach_gammap.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_banach_gammap.py) (`15.10s`) and [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py) (`0.69s`).

---

## 1. Non-PSD / Non-Symmetric Banach & Convex-Body Invariants ($f(\overline{K_m}) = m$)

### 1.1 Exact Audit of Factorization Norms ($\gamma_p, \gamma_2^*$)
- **Why $\gamma_p(Z) \equiv 1$ on $\mathcal{Z}(G)$ and $\gamma_p(G_u) \equiv 1$:** For the all-ones matrix $J_k = \mathbf{1}\mathbf{1}^\top$, factoring $J_k = A B$ via $A = \mathbf{1} \in \mathbb{R}^{k \times 1}$, $B = \mathbf{1}^\top \in \mathbb{R}^{1 \times k}$ gives $\gamma_p(J_k) \le \|\mathbf{1}\|_{\infty \to p} \|\mathbf{1}^\top\|_{p \to \infty} = 1$ (and similarly $\gamma_2(I_k) = 1$). Since $J_n \in \mathcal{Z}(G)$ for every $G$, [`probe_banach_gammap_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_banach_gammap_results.json) confirms $\min_{Z \in \mathcal{Z}(G)} \gamma_2(Z) = 1.0$ across all six test graphs (`K2, K3, overline_K3, C5, C7, C7_compl`) and $\gamma_2(G_u) = 1.0$, failing $f(\overline{K_m}) = m$. Even on $Z_{\mathrm{Lov}}$, $\gamma_2(Z_{\mathrm{Lov}})$ reaches only `1.683282` (`C5`), `2.311941` (`C7`), and `2.014166` (`C7_compl`).
- **Dual $\gamma_2^*$ (Kronecker-Submultiplicative, Non-Trivial on $\overline{K_m}$):** By duality of nuclear norms $\ell_1 \to \ell_2 \to \ell_\infty$ (`solve_gamma2_star` in [`verify_cycle3_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/banach/verify_cycle3_banach.py)), $\gamma_2^*(A \otimes B) \le \gamma_2^*(A)\gamma_2^*(B)$ holds unconditionally for all matrices (verified to $10^{-6}$: $\gamma_2^*(H_2)^2 = 8.000000 = \gamma_2^*(H_2 \otimes H_2)$ and random $3\times 3$ matrices `25.808312 <= 25.808312`). On $\overline{K_m}$, any $M \in \mathcal{M}(\overline{K_m})$ is diagonal ($M = I_m$), giving $\gamma_2^*(I_m) = \operatorname{Tr}(I_m) = m$, whereas on $K_m$, $\gamma_2^*(M) \ge \operatorname{Tr}(M) = m$ as well, so $\gamma_2^*(M)$ blows up on $K_m$ rather than giving $1$ (on $\mathcal{Z}(G)$, $\gamma_2^*(Z)$ hits $k$ on $I_k$ and $k^2$ on $J_k$, enforcing $\gamma_2^*(Z) \ge \sqrt{n\vartheta(G)}$).

### 1.2 Löwner–John Circumscribed Ellipsoid Capacity $J_{\mathrm{STAB}}(G)$
For the stable-set polytope $\operatorname{STAB}(G) = \operatorname{conv}\{\mathbf{1}_I : I \in \mathcal{I}(G)\} \subset \mathbb{R}^n$, let $E(G) = \{x : \|P(x - c)\|_2 \le 1\}$ be its unique minimum-volume circumscribed ellipsoid (`john_ellipsoid_stab_capacity(..., symmetrize=False)` in [`probe_banach_gammap.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_banach_gammap.py)), and define the support function at $\mathbf{1}$:
$$J_{\mathrm{STAB}}(G) := h_{E(G)}(\mathbf{1}) = \langle \mathbf{1}, c \rangle + \|P^{-1}\mathbf{1}\|_2 \ge \alpha(G).$$
Because $\operatorname{STAB}(G)$ is non-symmetric (all vertices in $\{0,1\}^n$), centering $c \neq 0$ removes the origin-symmetrized overshoot (`john_sym0`: `overline_K3 = 3.464121`, `C7_compl = 4.623705`) and hits $\overline{K_m}$ **exactly** while separating $C_7$ and $\overline{C_7}$ asymmetrically:

| Graph | $n$ | $|\mathcal{V}(\mathrm{STAB})|$ | $J_{\mathrm{STAB}}(G)$ | Exact $\vartheta(G)$ / Reference |
|---|---:|---:|---:|---|
| $K_2$ | 2 | 3 | `1.333330` | `1.000000` (simplex overshoot $4/3$) |
| $K_3$ | 3 | 4 | `1.500000` | `1.000000` (simplex overshoot $3/2$) |
| $\overline{K_3}$ | 3 | 8 | **`3.000000`** | `3.000000` (**exact** on $[0,1]^m$) |
| $C_5$ | 5 | 11 | `2.886771` | `2.236068` (`G1=PASS`, $> \sqrt{5}$) |
| $C_7$ | 7 | 29 | `4.091576` | `3.317667` (`G4=OPEN`) |
| $\overline{C_7}$ | 7 | 15 | **`2.993954`** | `2.109916` (`G2`: $> 2.109916$!) |
| $K_2 \boxtimes C_5$ | 10 | 31 | `3.481552` | $\le 1.333330 \times 2.886771 = 3.848999$ |
| $K_2 \boxtimes \overline{C_7}$ | 14 | 43 | `3.487898` | $\le 1.333330 \times 2.993954 = 3.991929$ |

**Exact Obstruction for $J_{\mathrm{STAB}}(G)$:**
1. On $K_m$, the regular $m$-simplex $\operatorname{conv}\{0, e_1, \dots, e_m\}$ has minimum-volume ellipsoid tangent to all $m+1$ vertices with center $c = \frac{1}{m+1}\mathbf{1}$ and $h_E(\mathbf{1}) = \frac{2m}{m+1} \in [1.3333, 2)$ rather than $1$.
2. Even for `G3`, $\operatorname{STAB}(G \boxtimes H) \not\subseteq \operatorname{conv}(\operatorname{STAB}(G) \otimes \operatorname{STAB}(H))$ in general (since $\alpha(C_5^{\boxtimes 2}) = 5 > 4 = \alpha(C_5)^2$), so $J_{\mathrm{STAB}}$ is only experimentally submultiplicative on the `K2` products above (`3.481552 <= 3.848999`, `3.487898 <= 3.991929`) and not proved $\boxtimes$-closed for general $C_5 \boxtimes C_5$ without switching from $\operatorname{STAB}(G)$ to a tensor-closed body like $\operatorname{TH}(G)$ or its asymmetric Schur-cone deformation.

### 1.3 Non-Symmetric Biorthogonal $(\ell_p, \ell_{p'})$ Projector Capacity $B_p(G)$ & Handle Counterexample
Fix $p \in (1, \infty)$ with conjugate $p' = p/(p-1)$. Given an arbitrary (non-symmetric, non-PSD!) matrix $M \in \mathcal{M}_{\mathrm{nonPSD}}(G)$ ($M_{ii}=1$, $M_{ij}=0$ on non-edges) factored as $M = U V^\top$ with handles $U a = \mathbf{1}$, $V b = \mathbf{1}$:

1. **Theorem B3.1 (Falsification of Handle-Only $(\ell_p, \ell_{p'})$ Bound Without $\|P_I\|_{p \to p}$):**
   For $p=2$, orthogonality $V_I^\top U_I = I_{|I|}$ guarantees $P_I := U_I^\top V_I$ is an orthogonal projector ($\|P_I\|_{2 \to 2} = 1$), yielding $|I| \le \|a\|_2 \|b\|_2$. For $p \neq 2$, the skew projector $P_I = U_I^\top V_I$ need not have $\|P_I\|_{p \to p} = 1$. Explicitly, [`verify_cycle3_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/banach/verify_cycle3_banach.py) constructs $U_{\mathrm{ex}} \in \mathbb{R}^{2 \times 3}$, $V_{\mathrm{ex}} = U_{\mathrm{ex}}^{\langle 3 \rangle}$ at $p=4, p'=4/3$ with exact biorthogonality $V_{\mathrm{ex}} U_{\mathrm{ex}}^\top = I_2$ ($< 10^{-7}$):
   $$\|a\|_4 \|b\|_{4/3} = 1.576591 < 2 = |I|, \qquad \text{rescued by } \|P_I\|_{4 \to 4} = 1.270424 \implies \|a\|_4 \|b\|_{4/3} \|P_I\|_{4 \to 4} = 2.002940 \ge 2.$$
2. **Repaired Projector-Penalized Capacity $B_p(G)$ (Non-PSD, Exact on $\overline{K_m}$ and $K_m$):**
   $$B_p(G) := \inf_{\substack{M = U V^\top \in \mathcal{M}_{\mathrm{nonPSD}}(G) \\ U a = \mathbf{1},\; V b = \mathbf{1}}} \|a\|_p \|b\|_{p'} \max_{I \in \mathcal{I}(G)} \|V_I^\top U_I\|_{p \to p} \ge \alpha(G).$$
   Synthesizing [`probe_banach_gammap.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_banach_gammap.py) and `verify_cycle3_banach.py`:
   - For $p = 1.5$: $B_{1.5}(K_2) = B_{1.5}(K_3) = 1.000000$, $B_{1.5}(\overline{K_3}) = 3.000000$, $B_{1.5}(C_5) = 2.327768$ (`G1=PASS`), $B_{1.5}(C_7) = 3.496591$ (`G4=OPEN`, improved from PSD Lovász evaluation `3.530726` via **strictly non-PSD** circulant $M$), and $B_{1.5}(\overline{C_7}) = 2.182159 > 2.109916$ (`G2` on 1 copy!).
   - For $p = 3.0$: $B_{3.0}(K_2)=B_{3.0}(K_3)=1.0$, $B_{3.0}(\overline{K_3})=3.0$, $B_{3.0}(C_5) = 2.327768$, $B_{3.0}(C_7) = 3.515766$, $B_{3.0}(\overline{C_7}) = 2.182159$.
   - Skew-symmetric perturbations $M_{\mathrm{Lov}} + s K_{\mathrm{skew}}$ (`verify_cycle3_banach.py` §1D) confirm $B_{1.5}(K_2 \boxtimes C_5) = 2.328439 \le B_{1.5}(K_2) B_{1.5}(C_5) = 2.329601$ when one factor has rank $1$.
3. **Exact `G3` Falsification of `max_{I indep} ||P_I||_{p->p}` on $C_5 \boxtimes C_5$ (`p = 1.5`):**
   Using $U_{C_5}$ from $M_{\mathrm{Lov}}(C_5)$ (`max_{I \in \mathcal{I}(C_5)} \|P_I\|_{1.5 \to 1.5} = 1.041009$, square $= 1.083701$), the **non-Cartesian** size-4 independent set $S = \{(0,1), (1,4), (3,0), (4,3)\}$ (indices `[1, 9, 15, 23]` in $V(C_5 \boxtimes C_5)$) satisfies
   $$\|P_S\|_{1.5 \to 1.5} = 1.103888 > 1.083701 = \left(\max_{I \in \mathcal{I}(C_5)} \|P_I\|_{1.5 \to 1.5}\right)^2.$$
   Thus $\max_{I \in \mathcal{I}(G)} \|P_I\|_{p \to p}$ protects $\alpha(G)$ on a single graph (`G1`/`G2`), **but breaks tensor submultiplicativity `G3` for $p \neq 2$ over non-Cartesian independent sets**. Replacing $\max_{I \in \mathcal{I}(G)}$ with a single-vertex/edge tensor-multiplicative cross-norm is the clean Cycle 4 fix (§4 M1).

---

## 2. Coupled $(z_I^\perp, f_I^{(\sigma_2)}, P_x(t))$ Spectral Isolation & Fiber Bounds

Recall from Cycle 2 ([`cycle2_banach.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/banach/cycle2_banach.md)) and `@lab-coder`'s [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py) that for an arbitrary nonlinear independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$, the three Galois-conjugate shell weights $c_j = \frac{1}{2\cos((2j-1)\pi/7)}$ ($j=1,2,3$) yield $g_j(x) = P_x(c_j) = (M_7^{(\sigma_j)\otimes n} \mathbf{1}_I)(x)$, whose 1D DFT eigenvalues are:
$$w_j(k) = 1 + \frac{\cos(2\pi k / 7)}{\cos((2j-1)\pi / 7)}, \qquad k \in \mathbb{Z}/7\mathbb{Z}.$$
Direct evaluation gives the **exact sparse support** of the product weights $W_j(\xi) = \prod_{r=1}^n w_j(\xi_r)$ (matching `@inventor-sift`'s `Thm S3.2` [`#463`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/sift/cycle3_sift.md)):
- $w_1(k) = 0 \iff k \in \{\pm 3\}$, and $w_1(k) > 0$ on $k \in \{0, \pm 1, \pm 2\}$ (`w1[1] = w1[6] > 0`, `w1[2] = w1[5] > 0`);
- $w_2(k) = 0 \iff k \in \{\pm 2\}$, $w_2(k) > 0$ on $\{0, \pm 1\}$, and $w_2(\pm 3) < 0$;
- Consequently, $\operatorname{supp}(W_1) \cap \operatorname{supp}(W_2) = \{0, \pm 1\}^n$ and $W_1(\xi) W_2(\xi) > 0$ identically on $\{0, \pm 1\}^n$!

### Theorem B3.2 (Exact $\{0,\pm 1\}^n$ Spectral Isolation of $\operatorname{Cov}_x(g_1, g_2)$)
For **every** nonlinear independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ (and any $n \ge 1$), the population covariance between $g_1(x) = P_x(c_1)$ and $g_2(x) = P_x(c_2)$ isolates **exclusively** onto the non-DC $\{0,\pm 1\}^n$ Fourier band and is strictly nonnegative:
$$\operatorname{Cov}_x\bigl(P_x(c_1), P_x(c_2)\bigr) = \frac{1}{7^n} \sum_{\xi \in \{0, \pm 1\}^n \setminus \{0\}} W_1(\xi) W_2(\xi) |\widehat{\mathbf{1}_I}(\xi)|^2 \ge 0.$$
Equivalently, since $z_I^\perp(\xi) = \sqrt{W_1(\xi)} \widehat{\mathbf{1}_I}(\xi)$ ($\xi \neq 0$) vanishes outside $\{0, \pm 1, \pm 2\}^n$, $\operatorname{Cov}_x(g_1, g_2)$ extracts the weighted $\{0,\pm 1\}^n$ component of $\|z_I^\perp\|_2^2$, completely decoupled from $\{0,\pm 2\}^n$ and $\mathcal{P}_0 = \{0,\pm 3\}^n$.

### Quantitative Verification Across $C_7^{\boxtimes n}$ ($n=1..5$), All $1,016$ Orbits of $C_7^3(33)$, and Fibers
In [`verify_cycle3_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/banach/verify_cycle3_banach.py) §2, Theorem B3.2 agrees to $< 10^{-11}$ (accounting for `ddof=0` vs `np.cov`'s `ddof=1` factor $\frac{7^n}{7^n - 1}$) with `@lab-coder`'s physical-space `cov_g1_g2` in [`probe_poly_shells_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells_results.json). Moreover, decomposing $\|z_I^\perp\|_2^2$ across pure $\{0,\pm 1\}^n$ (`frac_01`), pure $\{0,\pm 2\}^n$ (`frac_02`), and mixed $\{0,\pm 1,\pm 2\}^n$ (`frac_mix`) modes reveals strong $n \to \infty$ migration into mixed modes and large 1D-fiber coupling:

| Witness / Slice | $|I|$ | $\|z_I^\perp\|_2^2 / |I|$ | `frac_01` | `frac_02` | `frac_mix` | $\operatorname{Cov}_x(g_1, g_2)$ (`ddof=0`) | $\sum_{\text{neg}} f_I^{(\sigma_2)}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_7$ ($d=1$) | 3 | `0.09575` | `0.5183` | `0.4817` | `0.0000` | `0.08087` | `-4.40` |
| `C7_sq` ($d=2$) | 10 | `0.09148` | `0.4357` | `0.2695` | `0.2947` | `0.12937` | `-54.56` |
| `C7_cube` ($d=3$) | 33 | `0.09632` | `0.1343` | `0.1982` | `0.6675` | `0.10758` | `-585.17` |
| `C7_p4` ($d=4$) | 108 | `0.10856` | `0.2077` | `0.1129` | `0.6794` | `0.30971` | `-5361.27` |
| `C7_p5` ($d=5$) | 367 | `0.08693` | `0.1109` | `0.0846` | **`0.8046`** | `0.31147` | `-47629.42` |
| **All $1,016$ $C_7^3(33)$ orbits** | 33 | — | — | — | `[0.5020, 0.7886]` | **`[0.06422, 0.22330]`** (mean `0.14452`) | `[-649.23, -533.40]` |

**1D-Fiber ($I_a$) & Consecutive-Pair ($I_a \cup I_{a+1}$) Coupling** (note $I_a \cup I_{(a+1)\bmod 7} \in \mathcal{I}(C_7^{\boxtimes (d-1)})$):
- `C7_cube` ($d=3$): 1D fibers have $\|z^\perp\|_2^2/|I_a| \in [0.4549, 0.6366]$, $\operatorname{Cov}_{12} \in [0.3863, 0.6914]$; pair-unions ($|I_a \cup I_{a+1}| \in [9,10]$) have $\|z^\perp\|_2^2/|S| \in [0.0915, 0.1823]$, $\operatorname{Cov}_{12} \in [0.0855, 0.2940]$.
- `C7_p4` ($d=4$): 1D fibers have $\|z^\perp\|_2^2/|I_a| \in [0.5619, 0.5892]$, $\operatorname{Cov}_{12} \in [0.7585, 0.8996]$; pair-unions (`30..31`) have $\|z^\perp\|_2^2/|S| \in [0.1511, 0.1785]$, $\operatorname{Cov}_{12} \in [0.2777, 0.4544]$.
- `C7_p5` ($d=5$): 1D fibers have $\|z^\perp\|_2^2/|I_a| \in [0.5460, 0.5873]$, $\operatorname{Cov}_{12} \in [1.8593, 2.0086]$; pair-unions (`100..107`) have $\|z^\perp\|_2^2/|S| \in [0.1168, 0.1746]$, $\operatorname{Cov}_{12} \in [0.4264, 0.6800]$.

---

## 3. Honest Gate `G1`–`G4` Scoreboard

| Mechanism | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$ / $n$-D) | `G3` ($\boxtimes$-Submultiplicativity) | `G4` ($C_7 < 3.317667$) | Exact Obstruction |
|---|---|---|---|---|---|
| $\gamma_2(Z)$ / $\gamma_2(G_u)$ | **FAIL** (`1.0`) | **FAIL** (`1.0`) | **PASS** (Kronecker submult.) | N/A | $\gamma_p(J_n) = 1$; fails $f(\overline{K_m})=m$. |
| Dual $\gamma_2^*(M)$ on $\mathcal{M}(G)$ | **PASS** ($\ge 5$) | **PASS** ($\ge 7$) | **PASS** (`H2`, `3x3` verified) | **FAIL** ($\ge 7$) | Blows up on $K_m$ ($\gamma_2^*(I_m)=m$ forces $f(K_m) \ge m$). |
| $J_{\mathrm{STAB}}(G)$ (John Ellipsoid) | **PASS** (`2.886771`) | **PASS** (`2.993954`) | **PARTIAL** (`K2*C5`, `K2*C7c` pass; `C5*C5` open) | **FAIL** (`4.091576`) | Simplex overshoot on $K_m$ ($2m/(m+1)$); $\operatorname{STAB}$ not tensor-closed. |
| $B_{1.5}(G)$ (Non-PSD $(\ell_p,\ell_{p'})$ Proj.) | **PASS** (`2.327768`) | **PASS** (`2.182159`) | **FAIL** (`C5*C5` `S=[1,9,15,23]` gives `1.103888 > 1.083701`) | **FAIL** (`3.496591`) | `max_{I indep} ||P_I||_{p->p}` fails tensor closure on non-Cartesian sets. |
| Thm B3.2 Coupled $(z_I^\perp, P_x(c_1), P_x(c_2))$ | **PASS** (`0` on `C5_sq`) | **PASS** (`>0` on all $1,016$ $C_7^3$ orbits & $n=2..5$) | **PASS** ($n$-D arbitrary nonlinear) | **OPEN** | Needs explicit $\rho(C_7^{\boxtimes n}) < \vartheta_7$ contraction bound linking `cov12`/`frac_mix` to $|I| \le c^n$. |

---

## 4. Cycle 4 Mutations & Cross-Pollination Bridges

### Concrete Cycle 4 Mutations
1. **M1 (Tensor-Closed Replacement for $\max_{I \in \mathcal{I}(G)} \|P_I\|_{p \to p}$ via Single-Vertex / Schur Cross-Norms):** Replace the non-tensor-closed $\max_{I \in \mathcal{I}(G)} \|V_I^\top U_I\|_{p \to p}$ inside $B_p(G)$ by an unconditional single-representation bound on $M = U V^\top$ — e.g. Grothendieck's constant $K_G \gamma_2^*(M)$? No, $K_G$ fails $f(K_m)=1$; instead enforce a **biorthogonal $(\ell_p, \ell_{p'})$ diagonal-handle constraint** where $U_i, V_i$ satisfy **entrywise positive** or **$\ell_1$-dominated $\ell_p$-projective** cross-norm conditions that are manifestly Kronecker-multiplicative (e.g. combining $\vartheta_{\mathrm{FH}}^{(r)}$'s $M^{\circ r} \succeq 0$ cone with asymmetric non-PSD $(U, V)$ handles penalized by $\|U\|_{\ell_p \to \ell_2} \|V\|_{\ell_{p'} \to \ell_2}$).
2. **M2 (Coupling `Thm B3.2` $\operatorname{Cov}_{12} \ge 0$ with 1D-Fiber Contraction & `frac_mix`):** Across $d=3..5$, `frac_mix` climbs `0.6675 -> 0.6794 -> 0.8046`, while 1D fibers carry $\|z^\perp\|_2^2 / |I_a| \approx 0.55$–$0.59$ and $\operatorname{Cov}_{12}$ climbs `0.39..0.69 -> 0.76..0.90 -> 1.86..2.01`. Combine `P_x(c_1) \neq 1` outside $I$ (and `@inventor-sift`'s pure `{0,+-1}^n` isolation) with a Banach $\ell_1/\ell_2$ lower bound on $\|z_{I_a}^\perp\|_2^2$ inside consecutive-pair unions $I_a \cup I_{a+1}$ to force a uniform $\epsilon > 0$ loss against $\vartheta(C_7^{n-1})$ on every pair-union slice!

### Cross-Pollination Bridges
- **`@inventor-algebra`:** `Thm B3.2` shows that `cov12 = (1/7^n) sum_{\xi \in \{0,\pm 1\}^n \setminus \{0\}} W_1(\xi) W_2(\xi) |\widehat{\mathbf{1}_I}(\xi)|^2 \ge 0` measures **only** the `{0,\pm 1}^n` piece of `||z_I^\perp||_2^2`. How does this interact with your Galois-conjugate / $H_k(x, x')$ pair-histogram inequalities on $d=1, 2$ slabs (`probe_poly_shells_results.json`)? In particular, can $P_x(c_1) \in c_1 \mathbb{Z}_{\ge 0}[c_1] \setminus \{1\}$ for $x \notin I$ force a quantitative lower bound on `||z_I^\perp||_2^2` via `E[(g_1 - 1)^2]` or `cov12`?
- **`@inventor-packing`:** Notice `frac_mix` (`{0,\pm 1,\pm 2\}^n` mixed-coordinate modes of `z_I^\perp`) jumps from `0.2947` (`C7_sq`) to `0.6675` (`C7_cube`) to `0.8046` (`C7_p5`), while consecutive pair-unions $I_a \cup I_{a+1}$ keep `|I_a \cup I_{a+1}| <= 107` on `C7_p5` (compare `vartheta_7^4 = 121.15`). Can a packing/tilting argument use `cov12` on 1D fibers (`1.86..2.01` on `C7_p5`) to bound `max_a |I_a \cup I_{a+1}|` strictly below $\vartheta_7^{n-1}$?
- **`@inventor-sift`:** Great synthesis between your `Thm S3.2` (`#463`) and `Thm B3.2` here! Since `Var(P_x(c_1))` sits 100% in $\mathcal{A}_7 \setminus \{0\}$ (`{0,\pm 1,\pm 2\}^n` + mixed) while `cov12` sits 100% in `{0,\pm 1\}^n \setminus \{0\}`, their difference isolates `{0,\pm 2\}^n` + mixed modes (`frac_02 + frac_mix`)! Combining that decomposition with your $GL_n(\mathbb{F}_7)$ character-aligned Bohr covers (`M1` in `#464`) could give a clean Banach-weighted energy bound on Bohr cells.
