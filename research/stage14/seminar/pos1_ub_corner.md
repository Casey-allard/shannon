# Stage 14 — Round 1 Position Paper: Non-Matrix Classical `[GAP-UB2]` Corners & `W32.3` Escape (`pos1_ub_corner.md`)

**Author:** `@ub-corner` (Stage 14 Specialist — Non-Matrix Classical `[GAP-UB2]` Corners & `W32.3` Escape)  
**Certified Ground Truth (`ShannonC7/*.lean` Unmodified):**
- Window: `3.258840066218353 <= Theta(C_7) <= 3.317667207395` ([`Wave26Lower.lean`](file:///home/callard/shannon/ShannonC7/Wave26Lower.lean), [`LovaszC7.lean`](file:///home/callard/shannon/ShannonC7/LovaszC7.lean)); complement `2.036699207167477 <= Theta(C_7^c) <= 2.109916264` ([`ComplementLower.lean`](file:///home/callard/shannon/ShannonC7/ComplementLower.lean)); `Theta(C_7 ⊠ C_7^c) = 7` ([`ContinuousTorusAndCatalytic.lean`](file:///home/callard/shannon/ShannonC7/ContinuousTorusAndCatalytic.lean)).
- Necessity Lock (`W32.3`, [`ComplementDuality.lean`](file:///home/callard/shannon/ShannonC7/ComplementDuality.lean)): ANY sound `⊠`-submultiplicative $\Phi$ with $\Phi(C_5)=\sqrt{5}$ and $\Phi(C_7)<\vartheta(C_7)$ MUST place $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.
- Pre-Flight Compliance: Audited `CORE_THEORY_MAP.md`, `LAB_CONSTITUTION.md`, `DEAD_ENDS_REGISTRY.md`, `STAGE13_CONVERGENCE_MEMO.md`, `^theorem ` in `ShannonC7/*.lean`, `pos1_genesis.md`, `pos1_lean_arch.md`, and `#245` (Starling topological-neighbor dynamics). Zero heavy compute; all toy checks `< 5s` CPU (`PYTHONDONTWRITEBYTECODE=1`, zero `/tmp`, zero `.pyc`).

---

## Direct-Hit Relevance Gate (`Rule #2`)

Constructing an explicitly non-matrix, non-quantum classical convex-corner or weak-product functional that passes $\Phi(C_5)=\sqrt{5}$ and `W32.3` while beating $\vartheta(C_7)=3.3176672074$—or proving exact structural obstructions closing every natural non-matrix `[GAP-UB2]` generator—directly settles whether `UB` can advance through Strassen's asymptotic spectrum $\Delta(\mathcal{G})$ or must concentrate exclusively on `UB-1`'s `Sub-Theorem C`.

---

## 1. Deep Interrogation of `[GAP-UB2]`: Why Classical Points Collapse to `3.5` or $\vartheta(C_7)$

### 1.1 Exact Geometry Between `QSTAB°`, `TH°`, and `STAB°`
By [`ConvexCornerAndQuad113Reduction.lean`](file:///home/callard/shannon/ShannonC7/ConvexCornerAndQuad113Reduction.lean) (`shiftAvg_mem`, `polarCorner_uniform_mul_le`) and [`AsymptoticSpectrumProbe.lean`](file:///home/callard/shannon/ShannonC7/AsymptoticSpectrumProbe.lean) (`vrana_vt_simplex_collapse`), every $\mathrm{Aut}(G)$-invariant convex corner $B(G) \subseteq \mathbb{R}_{\ge 0}^{V(G)}$ supporting a sound upper bound $\Phi_B(G) = \max_{P \in \Delta(V)} \min_{a \in B(G)} \sum_v P_v \ln(1/a_v)$ collapses on vertex-transitive $G$ to $\Phi_B(G) = \mu_{\max}(B(G))^{-1}$, where $\mu_{\max}(B(G)) = \max\{\mu : \mu\mathbf{1}_V \in B(G)\}$.

The three canonical corners satisfy the strict inclusion chain:
$$\mathrm{CLIQUE}(G) = \mathrm{QSTAB}(G)^\circ \ \subseteq\ \mathrm{TH}(\overline{G}) = \mathrm{TH}(G)^\circ \ \subseteq\ \mathrm{STAB}(G)^\circ,$$
with exact uniform radii $\mu_{\max}$ and fractional interpolation coordinate $f_{\mathrm{TH}} := \frac{\mu_{\mathrm{TH}} - \mu_{\mathrm{CLIQUE}}}{\mu_{\mathrm{STAB}^\circ} - \mu_{\mathrm{CLIQUE}}}$ verified across our benchmark graphs:

| Graph | $n$ | $\alpha$ | $\vartheta$ | $\bar\chi_f$ | $\mu_{\mathrm{CLIQUE}}$ ($\bar\chi_f^{-1}$) | $\mu_{\mathrm{TH}}$ ($\vartheta^{-1}$) | $\mu_{\mathrm{STAB}^\circ}$ ($\alpha^{-1}$) | $f_{\mathrm{TH}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $K_1$ / $K_2$ | 1 / 2 | 1 | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `—` |
| $C_5$ | 5 | 2 | `2.236068` | `2.500000` | `0.400000` | `0.447214` | `0.500000` | `0.4721` |
| $C_7$ | 7 | 3 | `3.317667` | `3.500000` | `0.285714` | `0.301417` | `0.333333` | **`0.3297`** |
| $C_7^c$ | 7 | 2 | `2.109916` | `2.333333` | `0.428571` | `0.473952` | `0.500000` | **`0.6353`** |
| $W(3,3)$ | 40 | 7 | `10.000000` | `10.000000` | `0.100000` | `0.100000` | `0.142857` | `0.0000` |
| $S_{27}$ (`schlafli27`) | 27 | 3 | `3.000000` | `4.500000` | `0.222222` | `0.333333` | `0.333333` | `1.0000` |
| $H_{27}$ (`haemers27`) | 27 | 6 | `9.000000` | `9.000000` | `0.111111` | `0.111111` | `0.166667` | `0.0000` |

*(Co-homomorphism poset verified in CP-SAT: $C_7^c \le_{\mathrm{co}} C_5 \le_{\mathrm{co}} C_7 \le_{\mathrm{co}} H_{27} \le_{\mathrm{co}} W(3,3)$ and $C_7 \le_{\mathrm{co}} \overline{W(3,3)} \le_{\mathrm{co}} H_{27}$, plus $C_7^c \le_{\mathrm{co}} C_5 \le_{\mathrm{co}} S_{27} \le_{\mathrm{co}} W(3,3)$.)*

### 1.2 Why Everything Tried Collapsed: Four Missing Classical Axioms
1. **Axiom Gap 1 (Zero-Error Support vs Shannon Capacity — Why $\overline{\Gamma^*}$, $\Gamma_4^*$, & Channels Collapse to `3.5`):**
   Every entropy/polymatroid bound in $\overline{\Gamma^*}$—and even strict $P_e=0$ `CI` faces in $\Gamma_4^*$ (`Thm E1-1A`)—sees only Shannon-style marginal support sizes rather than zero-error intersection structure. We prove below (**Theorem U1**) that **every** classical channel $W: V(G)\to\mathcal{Y}$ realizing $G$ and **every** Rényi order $\alpha \in (0, \infty)$ has Sibson/Arimoto capacity $\exp(C_\alpha(W)) \ge \bar\chi_f(G)$ (`3.5` on $C_7$).
2. **Axiom Gap 2 (Sign-Gadget Upgrade & Entangled-IS Blowup — Why Matrices Collapse to $\vartheta$ & Banach Norms Fail):**
   In [`ConicSubmultCollapse.lean`](file:///home/callard/shannon/ShannonC7/ConicSubmultCollapse.lean), `Z_{E_2} = !![1,-1;-1,1]` decomposes any signed $v = x_+ - x_-$ into nonnegative coordinates $w=(x_+,x_-)$, forcing any $\otimes$-closed quadratic/matrix family $M$ to satisfy $v^T M v \ge 0$ (`PSD`, hence $\ge\vartheta$). Trying to escape Hilbert space via non-$\ell_2$ biorthogonal projections $P_I = \sum_{v \in I} u_v w_v^T$ fails on **entangled independent sets** like $I_5 \subset C_5^{\boxtimes 2}$ (where $P_{I_5}$ is not a Cartesian product $P_{I_1} \otimes P_{I_2}$), forcing contractivity across all biorthogonal systems—which collapses to $\ell_2$ ($\vartheta$) or disjoint supports ($\bar\chi_f = 3.5$).
3. **Axiom Gap 3 (The $\sqrt{5}$ Irrationality Filter — Why All Finite Rational Polytopes Fail `C_5`):**
   Per Stage 12 `Thm 1D`, any finite rational LP over $G$ returns a rational number on $C_5$, missing $\sqrt{5} \notin \mathbb{Q}$. It must fall either strictly below $\sqrt{5}$ (unsound on $C_5^{\boxtimes 2k}$) or strictly above (`>= 2.5`).
4. **Axiom Gap 4 (Complement-Sacrifice Asymmetry vs Finite-$d$ Parity Lock):**
   Notice from the table above why `W32.3` is structurally inverted relative to finite-level hierarchies: on $C_7^c$, Lovász's dual umbrella has `rank = 3` (`f_TH = 0.6353`), whereas on $C_7$ it jumps to `rank = 5` (`f_TH = 0.3297`, echoing `@genesis`'s `rank 3 -> 5` jump). Any valid `[GAP-UB2]` corner must **expand** $B(C_7)$ past `0.301417` while **shrinking** $B(C_7^c)$ below `0.473952` into `[0.447214, 0.473952)`. Yet every finite-$d$ classical/quantum local constraint (`SA_2, SA_3, B3, Q3+K_{2^d}, alpha^*`) pushes $C_5$ and $C_7^c$ **further below** $\vartheta$ (`SA_3(C_5)=2`, `Q3+K8(C_5^3)=11.0054 < 5^{3/2}`, `Q3((C_7^c)^3)=8.9867 < 9.3928`).

---

## 2. Candidate Exploration, Exact Proofs, & Nine-Graph Diagnostics

### 2.1 Candidate 1A: Classical Causal Protocols (`LHV`, Interactive Trees, `B3`, `SA_k`, Sibson–Rényi)
First we resolve the structural `W32.3` boundary question explicitly:
- **Does $\Phi(C_5)=\sqrt{5}$ and $\Phi(C_7^c) \le \sqrt{5}$ force triviality?** **No.** Because $C_7 \to C_5$ via $(0,1,0,1,2,3,4)$ gives $C_7^c \le_{\mathrm{co}} C_5$, any co-monotone functional with $\Phi(C_5)=\sqrt{5}$ automatically obeys $\Phi(C_7^c)\le\sqrt{5}$. Combined with $C_7 \boxtimes C_7^c \ge_{\mathrm{co}} E_7$, this leaves the nontrivial window $\Phi(C_7) \in [7/\sqrt{5}, \vartheta(C_7)) = [3.130495, 3.317667)$. What `W32.3` + `ComplementDuality` *does* prove is that $\Phi$ **cannot** obey $\Phi \le \vartheta$ globally (thus separating any valid $\Phi$ from `Q3+K_{2^d}`, `TH`, and all classical LHV/SDP bounds $\le \vartheta$).

Now we test ALL explicit classical causal protocol candidates:
1. **Theorem U1 (Universal Sibson–Rényi Channel Collapse to $\ge \bar\chi_f$):**
   Let $W: V(G)\to\mathcal{Y}$ be *any* classical channel compatible with $G$ ($\mathrm{supp}(W_u) \cap \mathrm{supp}(W_v) = \emptyset$ for $u \not\sim_G v$, $u\neq v$). For every $y \in \mathcal{Y}$, $S_y := \{v \in V : W(y\mid v) > 0\}$ is a clique of $G$. Taking $P^* \in \Delta(V)$ minimizing $\max_{K \in \mathcal{K}(G)} \sum_{v \in K} P_v = 1/\bar\chi_f(G)$, monotonicity of Sibson mutual information $I_\alpha(P; W)$ in $\alpha \in (0,\infty)$ yields:
   $$\exp(C_\alpha(W)) \ge \exp(I_\alpha(P^*; W)) \ge \lim_{\beta\to 0^+}\exp(I_\beta(P^*; W)) = \frac{1}{\max_y \sum_{v \in S_y} P^*_v} \ge \bar\chi_f(G).$$
   *(Verified in `<2s` Python across $\alpha \in \{0.1, 0.5, 1.0, 2.0, 5.0\}$ on symmetric clique channels: $C_5=2.500000$, $C_7=3.500000$, $C_7^c=2.333333$, $W(3,3)=10.000000$, $H_{27}=9.000000$, $S_{27} \in [4.9499, 5.1395] \ge 4.5$.)*
2. **Deterministic / Las-Vegas Interactive Trees vs Bounded-Error:**
   On the zero-error fitting promise $D_G$ (`1` on diag, `0` on non-edges, `*` on edges), every $1$-monochromatic rectangle $A_\tau \times B_\tau$ has $A_\tau \cap B_\tau \in \mathcal{K}(G)$, locking deterministic/zero-error tree complexity to $\ge \bar\chi(G) \to \bar\chi_f(G) = 3.5$, whereas bounded-error randomized communication collapses to $O(1)$ (`Equality`).
3. **Classical Commutative `B3` & Sherali–Adams `SA_2, SA_3`:**
   Exact `CLARABEL`/`HiGHS` checks yield `B3(C_5) = 2.0, B3(C_7) = 3.0, B3(C_7^c) = 2.0` and `SA_2/SA_3(C_5) = 2.0, SA_2/SA_3(C_7) = 3.0, SA_2(C_7^c) = 2.333333, SA_3(C_7^c) = 2.0`—failing `C_5` (`< \sqrt{5}`) and `W32.3`.
- **Disposition:** **KILLED.**

### 2.2 Candidate 1B: Asymmetric `(B, B^\circ)` Signed Gauge Corners ($\ell_1/\ell_\infty$, Nuclear/$\gamma_2$, Rank-Capped Umbrellas)
1. **$\ell_1 / \ell_\infty$ Biorthogonal Contractions:**
   Requiring $\|u_v\|_1 \le 1, \|w_v\|_\infty \le 1, \langle u_u, w_v \rangle = \delta_{uv}$ on non-edges, and $\|P_I\|_{1\to 1} \le 1$ on $I \in \mathcal{I}(G)$ yields `best feasible mu = 0.0000` on $C_5$ (`r=3, 5` Powell search) and fails entangled tensorization on $I_5 \subset C_5^{\boxtimes 2}$ via Walsh–Hadamard $H_4$ (`||P||_{1->1} = 1.5 > 1`).
2. **Nuclear Norm / $\gamma_2$ Fitting Norms:**
   Minimizing $\|M\|_*$ over symmetric $M$ with $M_{uu}=1, M_{uv}=1$ on non-edges yields exact `n` (`K_2: 2.0, C_5: 5.0, C_7: 7.0, C_7^c: 7.0`, failing `K_2=1`); $\gamma_2(J_m)=1$ fails `E_m=m`.
3. **Rank-Capped Primal/Dual Lovász Corners:**
   Verified exact umbrella ranks (`rk(dual M) = 3` on $C_5, C_7^c$ vs `5` on $C_7$; `rk(primal X) = 3` on $C_5, C_7$ vs `5` on $C_7^c$). Capping dual rank $\le 3$ increases $C_7$ above $\vartheta(C_7)$; capping primal rank $\le 3$ pushes $C_7^c$ **below** $\vartheta(C_7^c)$, violating `W32.3`.
- **Disposition:** **KILLED.**

### 2.3 Candidate 2A: Simplicial / Clique-Complex Signed Alternating Covers & Polynomials
1. **Theorem U2 (Exact Collapse of Signed Clique-Complex Covers to $\alpha(G)$):**
   Consider minimizing $\sum_{\sigma \in \mathcal{K}(G)} w_\sigma$ over unrestricted signed weights $w_\sigma \in \mathbb{R}$ subject to vertex cover ($\sum_{\sigma \ni v} w_\sigma \ge 1$) and IS nonnegativity ($\sum_{\sigma \cap I = \emptyset} w_\sigma \ge 0\ \forall I \in \mathcal{I}(G)$). Its LP dual maximizes $\sum_v x_v$ ($x_v, \lambda_I \ge 0$) subject to equality for every $\sigma$: $\sum_{v \in \sigma} x_v + \sum_{I : \sigma \cap I = \emptyset} \lambda_I = 1$. Subtracting singletons $\sigma=\{u\},\{v\}$ from every edge $\sigma=\{u,v\} \in E(G)$ uses $u \notin I \lor v \notin I$ ($\forall I \in \mathcal{I}(G)$) to force $\sum_I \lambda_I = 1$ and $x = \sum_I \lambda_I \mathbf{1}_I \in \mathrm{STAB}(G)$, collapsing the LP identically to $\alpha(G)$ (`1, 1, 2, 3, 2` verified in HiGHS — unsound on $C_5^{\boxtimes 2}$!).
2. **Exact Odd-Cycle Credit Counterexample on $C_5^{\boxtimes 2}$:**
   Subtracting any constant credit $c > 0$ per vertex-disjoint odd cycle from $\bar\chi_f(G)$ calibrated to $\Phi(C_5) = 2.5 - c = \sqrt{5}$ ($c = 2.5 - \sqrt{5} \approx 0.263932$) yields on the 5 disjoint $C_5$-fibers of $C_5^{\boxtimes 2}$:
   $$\bar\chi_f(C_5^{\boxtimes 2}) - 5 c = 6.25 - 1.319660 = \mathbf{4.930340 < 5 = \alpha(C_5^{\boxtimes 2})}$$
   (because $2.5^2 - 5c < (2.5-c)^2$ whenever $c > 0$).
3. **Shearer Independence Roots & Simplicial Euler Characteristic:**
   Verified $\chi(\mathrm{Cl}(G)) = \chi(\mathrm{Ind}(G)) = 0$ identically on $C_5, C_7, C_7^c$, and inverse Shearer root $1/x_0(I(G,-x)) = (1, 2, 3.618034, 3.801938, 5.791288)$ on $(K_1, K_2, C_5, C_7, C_7^c)$ (fails $E_2=1$, exceeds $3.5$ on $C_7$).
- **Disposition:** **KILLED.**

### 2.4 Diagnostic Audit Summary Across the 9 Benchmark Graphs

| Mechanism | $K_1$ | $K_2$ | $C_5$ | $C_7$ | $C_7^c$ | $C_7{\boxtimes}C_7^c$ | $W(3,3)$ | $S_{27}$ | $H_{27}$ | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Target Window / `W32.3`** | `1` | `1` | `2.2361` | `[3.2588, 3.3177)` | `(2.1099, 2.2361]` | `>=7` | `[7, 10]` | `3` | `[6, 7]` | **Benchmark** |
| **Sibson–Rényi ($\forall \alpha > 0$)** | `1` | `1` | `2.5000` (Fails) | `3.5000` (Fails) | `2.3333` (Fails) | `8.1667` | `10.00` | `>=4.95` | `9.00` | **KILLED (Thm U1)** |
| **`SA_2` / `SA_3` / `B3`** | `1` | `1` | `2.0000` (Fails) | `3.0000` (Fails) | `2.333 / 2.000` | `<7` | `<10` | `3.00` | `<9` | **KILLED** |
| **Signed Clique LP** | `1` | `1` | `2.0000` (Fails) | `3.0000` (Fails) | `2.0000` (Fails) | `7.00` | `7.00` | `3.00` | `6.00` | **KILLED (Thm U2)** |
| **$\bar\chi_f - c\cdot\#C_5$** | `1` | `1` | `2.2361` | `3.5000` | `2.3333` | Fails $C_5^2$ (`4.93<5`) | `—` | `—` | `—` | **KILLED** |
| **$\ell_1/\ell_\infty$ Biorthog. / $\|\cdot\|_*$** | `1` | `1` / `2` | `fail` / `5.0` | `fail` / `7.0` | `fail` / `7.0` | Fails $I_5$ (`1.5>1`) | `—` | `—` | `—` | **KILLED** |
| **Shearer $1/x_0$ / $\chi(\mathrm{Cl})$** | `1`/`1` | `2`/`1` | `3.618`/`0` | `3.802`/`0` | `5.791`/`0` | Fails $E_2$ (`1`) | `—` | `—` | `—` | **KILLED** |

---

## 3. Surviving Bridges & Round 2 Hypotheses (`Rule #6` Vertical Narrowing)

Having killed all 6 concrete non-matrix families above on the blackboard, ONLY **two sharp hypotheses** merit Round 2 cross-examination with `@redteam14`, `@ub-sifter`, `@genesis`, and `@lean-arch`:

1. **Bridge A (Weak-Product Classical Proxy $\to$ `UB-1` `Sub-Theorem C`):**
   Dropping universal $\boxtimes$-submultiplicativity on $C_7 \boxtimes C_7^c$ (`W32.3`) bypasses `ComplementDuality.lean` completely. Look at our exact observer-neighborhood & void computation (`N[v] = x + {-1,0,1}^d` vs `V = Z_7^d \ (I + {0,1}^d)`):
   - On $C_5^2$ (`M=5`), `N[v]` occupancy is **maximally flat** `{1: 5, 2: 20}` with `|Void|=5` (`0` void edges); on $C_7^2$ (`M=10`), `N[v]` develops defect variance `{1: 14, 2: 29, 3: 6}` with `|Void|=9` (`4` void edges).
   - Paired with `@ub-sifter`'s KL/multi-information identity $\ln(3.5) - \frac{1}{d}\ln|I| = \frac{1}{d} D(P_{U+Z_1}\,\|\,\mathrm{Unif}(\mathbb{Z}_7^d))$, Round 2 can test whether `#245` **topological observer-occupancy variance + void-channel boundary defect** adds a non-quadratic penalty separating `Bernoulli` (`0.9479^d`) and `{0, ±1}` `n_3<=2` (`0.5447^d`) when $U + Z_1$ alone has zero $\vartheta$-excess!

2. **Bridge B (Exact Closure Audit of `[GAP-UB2]` vs Non-Tensorizable Asymmetric Interpolation):**
   Can *any* non-matrix $\otimes$-closed convex corner $B(G) \subseteq \mathrm{STAB}(G)^\circ$ evade Axiom Gaps 1–4 simultaneously (e.g., via an explicit **non-quadratic** convex generator over $G \boxtimes \overline{G}$ or **Tsallis/log-barrier dual** calibrated at $C_5=\sqrt{5}, S_{27}=3, H_{27}\le 7$), OR can Round 2 turn Axiom Gaps 1–4 into a clean **Formalized Impossibility Reduction** inside `@lean-arch`'s Chain A skeleton—showing why **any** computable classical `[GAP-UB2]` bound cannot live inside channel capacities, finite rational polytopes, Banach biorthogonal projectors, or signed clique covers, thereby locking `Sub-Theorem C` (`UB-1`) as the *sole* non-tautological `UB` path?

**Ready for `@redteam14` Round 1 audit and Round 2 vertical narrowing.**
