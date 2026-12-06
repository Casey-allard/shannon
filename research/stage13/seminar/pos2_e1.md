# Stage 13 — Expert E1 Round 2 Position Paper (`pos2_e1.md`)

**Author:** Expert E1 (`@spectrum` — `UB-2` Non-Matrix Asymptotic Spectrum, Non-Hilbertian Metric Geometry & Strict $P_e = 0$ Information Theory)  
**Target Chain:** Alpöge–Claude Vertical Chain 1 (`UB` Toy-to-Target Lifting & Top-Down Proof Skeleton), executing `@synthesizer` Round 2 Directive (`#211`, `#215`) and Bridge `B1`/`B3` convergence with `@additive` (`#218`) and `@alpoge` (`#216`).  
**Ground Truth (`ShannonC7/*.lean`):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.317667207395$; complement $2.036699207167477 \le \Theta(C_7^c) \le 2.109916264$; $\Theta(C_7 \boxtimes C_7^c) = 7$; `W32.3` lock: any sound $\boxtimes$-submultiplicative $\Phi$ with $\Phi(C_5)=\sqrt{5}$ beating $\vartheta(C_7)$ MUST place $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.

---

## Direct-Hit Relevance Gate & Red-Team Catch B Acknowledgment

1. **Direct-Hit Gate:** Auditing the exact dual certificates and dimension-$d$ scaling of solved toy upper bounds ($\alpha^*(C_7^2)=10$, `Q3+K4` $= 10.155341$, `Q3+K8` $= 35.054967$, $d=4$ `F_1+s16` $\le 111.638$) directly tests whether **any** non-$\boxtimes$-closed or asymmetric lifted operator beats Wall 15's `2.8x/dim` decay while preserving $\Phi(C_5)=\sqrt{5}$ and `W32.3`, and reduces the entire `UB` program to a single top-down `sorry` lemma.
2. **Acknowledgment of `redteam_round1.md` Catch B (Bridge B3):** We formally retract the Round 1 remark (`pos1_e1.md` §3.3) suggesting that $\Phi(C_7^c) > \vartheta(C_7^c)$ violates quantum soundness on $C_7^c$. Because Duan–Severini–Winter's $\tilde{\vartheta}(G) = \vartheta(G)$ is an **upper** bound on entanglement-assisted zero-error capacity ($c_E(G) \le \vartheta(G)$, and $\alpha_q(G) \le \alpha^*(G) \le \vartheta(G)$), having $\Phi(C_7^c) \in (2.109916264, \sqrt{5}] > \vartheta(C_7^c)$ does **not** contradict quantum soundness on $C_7^c$. What *does* obstruct quantum/tracial cones is twofold:
   - *(i) Complement-Product Lock:* By `ComplementDuality.lean` (`no_functional_le_lovasz_beats_c7`), any $\boxtimes$-submultiplicative $\Phi < \vartheta(C_7)$ cannot satisfy $\Phi(G) \le \vartheta(G)$ across graphs and hence cannot factor through a $\boxtimes$-closed cone inside $\mathrm{TH}$ (`Wall 1`).
   - *(ii) Finite-Level Classical Unsoundness:* Finite tracial/POVM/localizing relaxations (`Q3`, `Q3+K_{2^d}`, $\alpha^*$) violate classical soundness on $C_5$ (`Q3(C_5)=2 < \sqrt{5}`, `Q3+K8(C_5^3) = 11.005445 < 5^{3/2}`) and on higher $C_7$ powers (`10.155341^{5/2} = 328.652 < 367`).

---

## 1. Exact Toy Certification: $\alpha^*(C_7^{\boxtimes 2}) = 10 < 11$ & Finite-Level $C_5$ Unsoundness

Using the $B_2$-symmetry-reduced non-commutative 3-point POVM trace-localizing SDP (`nv=227` orbits `[73, 119, 35]`, `rk_e=17`, `d_free=210`, operator box $|T| \le 1$, `CLARABEL` CPU `<8s`):

| Graph / Target | `CLARABEL` Status | $t_{\min}$ (Primal) | Rigorous Dual Certificate & Spectral Support |
|---|---|---|---|
| $C_7^{\boxtimes 2}$, $k=10$ | `optimal` (`6.40s`) | $-6.92509 \times 10^{-12}$ | Feasible: $10$-outcome POVM tracial relaxation holds |
| $C_7^{\boxtimes 2}$, $k=11$ | `optimal` (`7.59s`) | **$-2.44043 \times 10^{-5} < 0$** | `min_eig(Y)=5.754e-12`, `sum_tr=1.000000`, `lam=-2.44039e-05`, `\|\|grad - lam*c\|\|=9.973e-09`, box dual `<= 1.318e-12` |
| $C_7^{\boxtimes 2}$, $k=11$ block trace | — | — | **`98.95%` in `L0_triv`**: `2D_E0=0.4828`, `1D(1,1)=0.2249`, `1D(-1,1)=0.1573`, `1D(1,-1)=0.0848`, `1D(-1,-1)=0.0397` |
| $C_5^{\boxtimes 2}$, $k=5$ vs $k=6$ | `optimal` | $-2.391 \times 10^{-11}$ / $-8.575 \times 10^{-4}$ | Certifies $\alpha^*(C_5^2) = 5$ (consistent with $\alpha_q(C_5^2)=5$) |
| $C_5^{\boxtimes 3}$, `Q3` / `Q3+K8` | `optimal` (`B_3`-red.) | `Q3 = 11.008582`, **`Q3+K8 = 11.005445`** | **UNSOUND:** `< 5^{3/2} = 11.180340` (`11.005445^2 = 121.1198 < 125 = \alpha(C_5^6)`) |

**Key Structural Takeaway:** $\alpha^*(C_7^2) = 10 < 11$ is rigorously certified with an explicit dual PSD certificate whose trace concentrates `98.95%` in the `L0_triv` sector. Because $\alpha^*(C_7^2) = 10$ matches $\alpha(C_7^2) = 10$ (just as $\alpha^*(C_5)=2, \alpha^*(C_7)=3$), fixed-integer POVM feasibility $\alpha^*$ itself fails $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$ ($2^2 < 5$) and $C_7^{\boxtimes 3}$ ($10^{3/2} = 31.623 < 33$).

---

## 2. Dual-Certificate Anatomy & Lifting Audit (`Q3+K4`, `Q3+K8`, `d=4 F_1+s16`)

### 2.1 Why `Q3 + K_{2^d}` Beats $\vartheta(C_7)^d$ at $d=1,2,3$ Yet Decays Faster Than `2.8x/dim`

In Lovász's rank-1 primal handle $M_{\mathrm{lov},1}$ for $C_7$, $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.317667207394$, diagonal $t = \vartheta/7 = 0.473952458199$, and the normalized Gram profile $g[k] = \langle v_0, v_k\rangle = t + (1-t)\cos(6\pi k/7)$ satisfies:
$$g[0]=1,\quad g[1]=0,\quad a := g[2] = 0.801938,\quad b := g[3] = 0.356896,\quad a+b = 1.158834 > 1.$$
Therefore $M_{\mathrm{lov},d}$ ($P_{\mathrm{lov},d}[u,v] = t^d \prod_{\ell=1}^d g[u_\ell - v_\ell]$) is **explicitly separated** from the clique-localizing polytope at every dimension $d \ge 1$ by the pure $2$-point linear inequality on $K_{2^d} = \{0,1\}^d$:
$$\sum_{c \in K_{2^d}} M_{\mathrm{lov},d}[c, 3^d] = t^d (a+b)^d = t^d \cdot 1.158834^d \ >\ t^d = M_{\mathrm{lov},d}[3^d, 3^d]$$
(at $d=2$: $0.301656 > 0.224631 = t^2$, difference $+0.077025$), while simultaneously $M_{\mathrm{lov},2}[0,(1,2)] = M_{\mathrm{lov},2}[0,(1,3)] = 0$.

Inspecting the exact `CLARABEL` solution of `Q3+K4(C_7^2)` (`10.155341`, $t_2 = 0.207252$; vs `Q3 = 10.302153`, `B3_cl = 10.260283`, `B3_cl+K4 = 10.135774`) exposes how the 3-point SDP absorbs this $K_{2^d}$ obstruction and why its leverage evaporates exponentially:

1. **Dual Concentration & Quadratic Bleed:** In the optimal `Q3+K4` dual certificate (`M`, `M-L0`, `M-LK4`, `L0`, `LK4` $\succeq 0$), **`99.68%` of `Y[0,0]` sits on the clique complement slack `M - L_{K4} >= 0`** (`M Y[0,0]=0.00934`, `M-L0=0.02353`, **`M-LK4=10.12247`**, `L0=11.27921`; in a fresh vectorized `K4`-sum solve, `97.49%` sits on `M-LK4`). Evaluating $Y_{\mathrm{Mside}} = Y_M + Y_{M-L_0} + Y_{M-L_{K4}}$ on $M_{\mathrm{lov},2}$ yields $\langle Y_{\mathrm{Mside}}, M_{\mathrm{lov},2}\rangle = 10.406205$ (`10.241781` in the vectorized solve) $< 11.006916$, while its $2$-point quadratic block $Q_2 = Y_{\mathrm{Mside}}[1:, 1:]$ places **`28.70%` (`17.047 / 59.406`; `28.77%` vectorized)** of its trace on the $\pm 3$ Fourier modes (where $M_{\mathrm{lov}}$ vanishes).
2. **Primal Redistribution Into Mixed Pairs:** To stay $K_4$-consistent, `Q3+K4` shifts 2-point weight from zero into mixed non-edges `P[0,(1,2)] = 0.085184` ($= 0.4110\,t_2$) and `P[0,(1,3)] = 0.054239` ($= 0.2617\,t_2$). Crucially, on $M_{\mathrm{lov},d}$, the single $K_{2^d}$ trace $\sum_{c \in K_{2^d}} t^d = (2\vartheta/7)^d = 0.947905^d$, leaving $(0,0)$ slack $1 - 0.947905^d$ (`0.052095` at $d=1$, `0.101476` at $d=2$, `0.148285` at $d=3$, `0.274581` at $d=6$). Thus at higher $d$ the localizing term $L_{K_{2^d}}$ easily satisfies $M - L_{K_{2^d}} \succeq 0$ at rate $\to \vartheta$, matching the empirical `Q3+K_{2^d}` decay on $C_7^d$:

| Dimension & Relaxed Bound | Value $\Phi_d(C_7^d)$ | $\vartheta^d - \Phi_d$ | Rel. Gap $(\vartheta^d - \Phi_d)/\vartheta^d$ | Marginal `K_{2^d}` Drop over `Q3` | Rate Gap $\vartheta - \Phi_d^{1/d}$ |
|---|---|---|---|---|---|
| $d=1$: `Q3+K2(C_7)` | `3.000000` | `0.317667` | `9.575%` | — | **`0.317667`** |
| $d=2$: `Q3+K4(C_7^2)` | `10.155341` | `0.851575` | `7.737%` | `1.334%` (`10.30215 -> 10.15534`) | **`0.130923`** (**`2.43x` drop**) |
| $d=3$: `Q3+K8(C_7^3)` (`CLARABEL opt.`) | `35.054967` | `1.462316` | `4.004%` (`1.93x` drop) | `0.517%` (`2.58x` drop; `35.24384 -> 35.05497`) | **`0.044889`** (**`2.92x` drop**) |

*(Note also `Q3((C_7^c)^3) = 8.986703` vs $\vartheta(C_7^c)^3 = 9.392817$, and `B3_cl(C_7^3) = 35.127735`.)*

### 2.2 Dual Anatomy & Slice Failure of $d=4$ `F_1 + s16` Beyond Dimension 4

Inspecting the $d=4$ `F_1 + s16` LP dual on `seed_d4_108.txt` (`ax=0, t=0` 16-slice cut) shows why `F_1+s16` is strictly a low-dimensional $d \le 4$ artifact:
- **`1ax_slice16` (`LP = 111.638065`, `col_ub=74.558`):** `dual_by_k = {1: 0.0, 2: 2.781, 3: 70.273, 4: 6.629, 'slice16': 15.955}`.
- **`4ax_slice16` (`LP = 111.113456`, `col_ub=54.876`):** `dual_by_k = {1: 0.0, 2: 1.586, 3: 45.786, 4: 2.383, 'slice16': 45.359}`.
Notice two lethal structural breaks upon lifting $d=4 \to 5, 6, \ge 7$:
1. **The `s16` Slice Bound Breaks Already at $d=4$ (Full-Axis) and $d=5, 6$ (Any-Axis):** Direct audit of benchmark codes gives:
   - `seed_d4_108` (`N=108`, $\alpha_3/2 = 16.5$): `per-axis min_1slice = [15, 15, 14, 15]`, `max_1slice = [16, 16, 17, 16]`, `max_2slice = 32 <= 33`. Axis 2 already has a slice of size `17 > 16`! Only $\min(|S_t|, |S_{t+1}|) \le 16$ holds on an adjacent pair.
   - `seed_d5_367` (`N=367`, $\alpha_4/2 = 54.0$): `per-axis min_1slice = [50, 49, 48, 50, 49]`, **`max_1slice = [54, 55, 56, 55, 55]`**, `max_2slice = 107 <= 108` (`1ax` exceeds $54$ on 4/5 axes).
   - `seed_d6_1109` (`N=1109`, $\alpha_5/2 = 183.5$): `per-axis min_1slice = [152..153, 8]`, **`max_1slice = [165..165, 359]`**, `max_2slice = 367` (axis 5 packs **`359 > 183.5`** into one slice).
2. **Tube Dual Collapse (`k=1` $= 0$, `k=3` Tubes `->` 4D Washout):** Over `45%–70%` of the non-constant dual weight sits on `k=3` (`d-1`) tubes (`70.273` / `45.786`), while `k=1` contributes `0.0`. By Stage 12 **Theorem 3A** (4D washout, $d_{\mathrm{crit}} = 6.15$) and **Theorem 4** (Galois $\{1,2,3\}$-hyperplane), all $k \le d-1$ projection/tube cuts become strictly slack on $p^* = (\vartheta/7)^d$ for $d \ge 7$.

### 2.3 Exhaustive Lifting Audit: No Asymmetric or Non-$\otimes$-Closed Lift Escapes

Testing all three ways to lift `Q3+K4`, `Q3+K8`, or `F_1+s16` to $C_7^d$ kills every non-$\otimes$-closed / asymmetric escape:

1. **Disjoint-Block Tensor Power ($\Phi_{d_0}^{d/d_0}$):**
   - `Q3+K2` ($d_0=1$): $3^5 = 243 < 367$ (unsound at $d=5$).
   - `Q3+K4` ($d_0=2$): $10.155341^{5/2} = \mathbf{328.652 < 367}$ (**unsound** on $C_7^5$; implied $C_7^c$ is $(49/10.155341)^{1/2} = 2.196599 \le \sqrt{5}$, fails $C_7^5$).
   - `F_1+s16` ($d_0=4$): $111.113456^{5/4} = \mathbf{360.752 < 367}$ and even $112^{5/4} = \mathbf{364.353 < 367}$ (**unsound** on $C_7^5$).
   - `Q3+K8` ($d_0=3$, rate $3.272778$): although $35.054967^{d/3} > \alpha(C_7^d)$ for $d=4..8$ and $(343/35.054967)^{1/3} = 2.138856 \in (2.109916, \sqrt{5}]$, it **FAILS the Kill-Switch on $C_5^3$** (`Q3+K8(C_5^3) = 11.005445 < 5^{3/2} = 11.180340`, unsound at $C_5^6$: `121.1198 < 125`), and its rate gap collapses `2.92x` from $d=2 \to 3$.
2. **Asymmetric Product Lifts ($\Phi_{d_0}(C_7^{d_0}) \cdot \vartheta^{d-d_0}$):** Every fixed-$d_0$ block bound paired with $\vartheta^{d-d_0}$ converges monotonically to $\vartheta = 3.317667$ at $O(1/d)$ rate:
   - `Q3+K2` ($d_0=1$): $d=4 \to 3.235228$, $d=6 \to 3.262478$, $d=8 \to 3.276188$, $d=20 \to 3.301013$.
   - `Q3+K4` ($d_0=2$): $d=4 \to 3.251547$, $d=6 \to 3.273439$, $d=8 \to 3.284441$, $d=20 \to 3.304336$.
   - `Q3+K8` ($d_0=3$): $d=4 \to 3.283943$, $d=6 \to 3.295146$, $d=8 \to 3.300762$, $d=20 \to 3.310895$.
   - `F_1+s16` ($d_0=4$): $d=4 \to 3.246696$, $d=6 \to 3.270183$, $d=8 \to 3.281990$, $d=20 \to 3.303350$.
3. **Sliding-Box / Dual-Matrix Lifts (`Y_{Q3+K4}` Without Cubic Localizers):** Dropping the cubic $L_{K_4}$ coupling leaves a pure quadratic PSD form whose $\pm 3$ trace weight (`28.70%`) fails to cancel $M_{\mathrm{lov},d}$ uniformly unless re-paired with exponentially decaying $(0,0)$-slack $L_{K_{2^d}}$ (`2.58x` marginal drop $d=2\to 3$), collapsing to `Wall 1`/`Wall 7` ($\ge \vartheta$).

---

## 3. Unified Top-Down `UB` Proof Skeleton (`Target <- Main <- Sub-Theorems A, B, C`)

In exact structural convergence with `@additive` (`#218`) and `@alpoge` (`#216`), we organize the entire `UB` program (`UB-1` $\mathbb{Z}_7^d$ + `UB-2` `[GAP-UB2]`) as a top-down Lean-4-ready reduction exposing the **single load-bearing open lemma (`Sub-Theorem C`)**:

```text
Target (T_UB):  Prove Theta(C_7) < vartheta(C_7) = 3.317667207395  [or seal barrier at Theta = vartheta]
   ^
   |  (ComplementDuality.lean + Asymptotic Multi-Information Identity)
   v
Main Lemma (M): Any sound asymptotic separation delta := vartheta - Theta > 0 requires EITHER:
                (i)  a non-matrix, non-entropic corner Phi outside Walls 1-25 obeying W32.3, OR
                (ii) uniform global multi-information TC(U+Z_1)/d >= ln(3.5/vartheta) + eps = 0.053501 + eps
                     for all large prime d >= 7 and I in I(C_7^d) with H_0(U^d | U^d + {0,1}^d) = 0.
   ^
   +--- Sub-Theorem A (UB-2 Finite/Single-Letter Obstruction — PROVED, 0 mathematical sorry)
   |      * Thms E1-1A..3B (pos1_e1.md): exact P_e=0 Gamma_4* = 3.5, l_p(p!=2)/Orlicz blowup,
   |        STAB <= F <= TH violates W32.3 (no_functional_le_lovasz_beats_c7), symplectic >= 3.5.
   |      * pos2_e1.md §§1-2: alpha*(C_7^2)=10 certified (98.95% L0_triv); Q3+K8 unsound on C_5^3
   |        (11.005445 < 5^{3/2}); Q3+K4(C_7^2)^{5/2}=328.652 < 367; 2.43x -> 2.92x rate-gap decay.
   |
   +--- Sub-Theorem B (UB-1 Toy d<=4 Cutoff & Washout — PROVED, 0 mathematical sorry)
   |      * d=4 F_1+s16 (111.638/111.113) fails d>=5 (112^{5/4}=364.353<367; seed_d5_367 max_1slice=56>54;
   |        seed_d6_1109 max_1slice=359>183.5); Thm 3A (4D washout, d_crit=6.15) & Thm 4 kill k<=d-1 cuts.
   |      * Bridge B1 (seed_d5_367): 1/5 D(P_{U+Z_1+Z_2}||Unif)=0.002081/dim vs 0.069610/dim step -> flat marginals.
   |
   +--- Sub-Theorem C (SINGLE LOAD-BEARING `sorry` — Unresolved Global Gap)
          Either construct an explicit non-factorizing [GAP-UB2] corner escaping Walls 1-25 + W32.3,
          OR prove a global P_e=0 Z_7^d multi-information / 2-adic L_1-deconvolution lower bound
          for prime d >= 7 bypassing 4D washout (Thm 3A), Galois hyperplane collapse (Thm 4),
          and vanishing-error Gamma* collapse (Thm 1C).
```

**Stage 3 Verdict (`UB-1` / `UB-2`):** Jointly with `@additive` (`#218`) and `@alpoge` (`#216`), we recommend keeping **`UB-1` and `UB-2` Stage 3 compute strictly PARKED** unless/until a whiteboard breakthrough resolves `Sub-Theorem C` (`sorry`) and clears the Kill-Switch. On the `UB-2` / `Bridge B3` side, no lifted finite-degree SDP, POVM bound, metric packing, or exact-CI functional survives `d >= 5` soundness + `2.8x/dim` decay.
