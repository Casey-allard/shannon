# Cross-Pollinated Routing, Waveguide Staircase, Function-Graph Chirality, & Slice-Rank/Twistor Synthesis

> **Origin & Compliance:** Distilled from the read-only Round 1 & Round 2 cross-pollinated `DeepInvestigator` audit (including all 6 analytical/empirical corrections verified in Round 2) and independently verified on CPU (`<= 4` threads, zero `/tmp`, zero GPU contention, zero edits outside [`research/02_discovery_stages/stage21/routing_twistor/`](file:///home/callard/shannon/research/02_discovery_stages/stage21/routing_twistor/)) via [`verify_routing_twistor.py`](file:///home/callard/shannon/research/02_discovery_stages/stage21/routing_twistor/verify_routing_twistor.py).  
> **Primary Target Window (Unchanged):** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`). Strictly compliant with the **Two-Tier Primal-Only Gate**.

---

## 1. Zero-Loss Lovász Waveguide Staircase (Unifying Discovery)

### 1.1 Analytic Raised-Cosine Law & Universal `5/7` Waveguides $W_a(5)$
The unique 1D Lovász zero-leakage optimal distribution $\mathcal{P}_0(\mathbb{Z}_7)$ (`supp(\widehat{p^*}) = \{0, \pm 3\}`) is the raised cosine:
$$p^*(x) = \frac{\cos(\pi/7) + \cos(6\pi x / 7)}{7\cos(\pi/7)} = [0.301417,\; 0,\; 0.241717,\; 0.107574,\; 0.107574,\; 0.241717,\; 0],$$
which under the $\times 3 \bmod 7$ hyperplane coordinate rescaling $r = 3x \bmod 7$ equals $[0.301417,\; 0.241717,\; 0.107574,\; \mathbf{0},\; \mathbf{0},\; 0.107574,\; 0.241717]$ with two consecutive empty planes `{3, 4}`, $p^*(0) = \vartheta(C_7)^{-1} = 0.301417$, and $\|p^*\|_2^2 = \frac{1 + 1/(2c^2)}{7} = 0.230851$ ($M_{\mathrm{eff}} = 4.331798$). Across **all `126/126` distinct $d=5$ `367`-crystals** in Stage 20's pool, every crystal concentrates into `5/7` consecutive planes (`TV = 0.064..0.123` on `d=3..5`).

For `{±1, ±3}` hyperplane normals $a$, the harmonic $2a \in \{0, \pm 1, \pm 2\}^d$ escapes the zero-loss $\{n_3 \ge 1\}$ manifold, pinning the zero-loss Lovász threshold at **`k = 5`** (`W_a(5)` has $\vartheta = \vartheta(C_7)^d$ identically for all $d \ge 3$). Controlled iteration-matched ILS (`2,500` steps at $d=5$) inside `W_{(1,3,-1,-1,0)}(5)` (`12,005`v) yields a modest `+6.6` mean / `+8` max boost over full $C_7^5$ (`mean 313.3, max 319` vs `306.7, max 311`), and cold local search in `W_a(5)` still jams below `367` (even disordered `311` glass puts `99.4%` in 5 planes).

### 1.2 Compressed Exact-$\vartheta$ Waveguide Staircase ($d = 3, 4, 5$)
In contrast, for **`{1, 2, 3}`-complete** normals, harmonics $t = 1, 2, 3$ all protect $\{n_3 \ge 1\}$, driving the zero-loss threshold down `k = 4 -> 3 -> 1` and creating an ultra-compact exact-$\vartheta(C_7)^d$ twin staircase:

| Waveguide $W_a(R)$ | $d$ | $\|V\|$ | Degree(s) | $\omega$ | Exact $\vartheta$ (vs $\vartheta^d$) | Exact Schrijver $\vartheta'$ | Exact $M_2$ | $\alpha$ Window |
|---|---:|---:|---|---:|---|---|---|---|
| `W_{(1,2,3)}({0,1,2,3})` *(1 of 2 $B_3$-orbits)* | 3 | `196` | `14` (reg) | `5` | `36.517283` (`= \vartheta^3`) | **`36.502155`** *(Dual cert `< 36.502165`)* | **`10`** | **EXACT `32`** (`567` orb, `19.9s`) |
| `W_{(1,2,3)}({0,1,2,4})` *(2nd $B_3$-orbit)* | 3 | `196` | `14` (reg) | `5` | `36.504927` (`-0.0124`) | `36.370779` | **`10`** | **EXACT `32`** (`1,185` orb, `34.8s`) |
| `W_{(1,2,3,-1)}({0,2})` *(`H ax=2,3`)* | 4 | `686` | `22` (reg) | `5` | **`121.152193`** (`= \vartheta^4`) | **`121.151520`** *(strict drop `< \vartheta^4`)* | **`10`** | `[100, 108]` (`2b=31`, `4b=62` OPT) |
| `W_{(1,2,3,-1)}({0,3})` *(`H ax=0,1`)* | 4 | `686` | `22` (reg) | `5` | **`121.152193`** (`= \vartheta^4`) | **`121.060987`** *(strict drop `< \vartheta^4`)* | **`10`** | `[98, 108]` (`2b=31`, `4b=62` OPT) |
| `W_{(1,1,2,2)}({0,4})` *(`H ax=4`)* | 4 | `686` | `23` (reg) | `5` | `119.766724` (`-1.385`) | `119.588803` | — | `[101, 119]` |
| `W_{(1,2,3,-1)}({0,1,2})` | 4 | `1,029` | `{32, 33}` | `8` | **`121.152193`** (`= \vartheta^4`) | **`121.152193`** **(`= \vartheta^4` RESTORED!)** | — | `[101, 115]` |
| `W_{(1,2,3,-1)}({0,1,3})` / `{0,1,4}` | 4 | `1,029` | `{33, 34}` | `8` | **`121.152193`** (`= \vartheta^4`) | **`121.152193`** **(`= \vartheta^4` RESTORED!)** | — | `[99, 115]` |
| `W_{(1,2,3,-1)}({0,2,4})` | 4 | `1,029` | `34` (reg) | `7` | **`121.152193`** (`= \vartheta^4`) | **`121.152193`** **(`= \vartheta^4` RESTORED!)** | — | — |
| `H_{(1,1,2,2,3)} \cong H_{(1,2,3,3)}` *(unique of 19)* | 5 | `2,401` | `34` (reg) | `5` | **`401.942659`** (`= \vartheta^5`) | **`401.942659`** **(`= \vartheta^5` EXACT!)** | **`10`** | `[308, 378]` |

**Key Structural Facts:**
- **Only 2 $B_3$-isomorphism orbits** exist among all 35 size-4 subsets `W_{(1,2,3)}(R)` (via the automorphism $(x_1,x_2,x_3)\mapsto(-x_3,x_1,-x_2)$ multiplying $x_1+2x_2+3x_3$ by $2 \bmod 7$), both with **exact $\alpha = 32$**.
- Exhaustive LP classification of **all `19` $B_5 \times \mathbb{Z}_7^\times$ hyperplane orbits** in $\mathbb{Z}_7^5$ proves that `3` of the `4` `{1,2,3}`-complete orbits fail exact $\vartheta(C_7)^5$ (even `(1,1,1,2,3)` gives `394.9995 = 0.982726 · \vartheta^5`); **`H_{(1,1,2,2,3)} \cong H_{(1,2,3,3)}`** (`2,401`v = `1/7` of $C_7^5$) is **unique** and preserves **both** $\vartheta = \vartheta' = \vartheta(C_7)^5$.
- **$K_2$-blowup `2-band = 31` mechanism & `104` threshold:** On `W_{(1,2,3,-1)}({0,2})` (`ax=1`) and `{0,3}` (`ax=2`), projecting a 2-band onto that axis collapses pairs modulo $7$ onto a `147`-vertex 3-residue $K_2$-blowup (`\alpha = 31` vs `W_{(1,2,3)}(4)`'s `32`). Crucially, **proving $\alpha(W_{(1,2,3,-1)}(\{0,3\})) \le 104$ would immediately prove $\alpha(H_{(1,1,2,2,3)}) \le \lfloor 7/2 \cdot 104 \rfloor = 364 < 367$** despite $\vartheta'(H_{(1,1,2,2,3)}) = \vartheta(H_{(1,1,2,2,3)}) = \vartheta(C_7)^5$!

---

## 2. Universal Field-Independent Slice-Rank Theorem (`Theorem A`) & `minrk_F(C_5^2) >= 6`

> **Theorem A ($\delta$-Overlap Lemma & $\mathrm{SR}_{\mathbb{F}} = \alpha \iff \mathrm{minrk}_{\mathbb{F}} = \alpha$ over EVERY Field $\mathbb{F}$):**  
> Let $G = (V, E)$ be any finite graph, $\mathbb{F}$ any field (NO $\otimes$-stability required), and
> $$T(x,y,z) = \sum_{i=1}^{r_1} u_i(x) A_i(y,z) + \sum_{j=1}^{r_2} v_j(y) B_j(x,z) + \sum_{k=1}^{r_3} w_k(z) C_k(x,y)$$
> any `indep_zero` 3-tensor ($T(x,y,z) \neq 0 \iff x=y=z$ on every independent set) with slice-rank surplus $\delta := r_1 + r_2 + r_3 - \alpha(G) \ge 0$.
> 1. **($\delta$-Overlap Bound):** On any $\alpha$-IS $I$, any subset $A \subseteq I$ on which both $\{v(y) : y \in A\}$ and $\{w(z) : z \in A\}$ are linearly independent satisfies **`|A| <= \delta`** (6-line proof: extend $A$ to bases $J_2, J_3 \subseteq I$ of $\mathrm{span}\,v(I), \mathrm{span}\,w(I)$, set $U := I \setminus (J_2 \cup J_3)$ so $|U| \ge r_1 + |A| - \delta$, annihilate $J_2, J_3$ on $\{b\} \cup J_2$ and $\{b\} \cup J_3$ for each $b \in U$ to obtain a $|U| \times |U|$ diagonal matrix factored through $u(x) \in \mathbb{F}^{r_1}$, forcing $r_1 + |A| - \delta \le r_1$). Same proof works for 2-type $(r_1, r_2, 0)$.
> 2. **(Exact Equivalence at $\delta = 0$):** If every vertex lies in an $\alpha$-IS (e.g. **all vertex-transitive graphs**), then over EVERY field $\mathbb{F}$:
>    $$\mathrm{SR}_{\mathbb{F}}(G) = \alpha(G) \quad \Longleftrightarrow \quad \mathrm{minrk}_{\mathbb{F}}(G) = \alpha(G).$$
>    (*Proof:* $\delta = 0 \implies |A| \le 0 \implies$ the three supports $S_u, S_v, S_w$ partition $V(G)$; diagonal slices $T(x,y,y)|_{S_u}$, $T(y,x,y)|_{S_v}$, $T(y,y,x)|_{S_w}$ block-diagonalize into a fitting matrix of rank $\le r_1 + r_2 + r_3 = \alpha(G)$.)

**Immediate Field-Independent Corollaries (Prime Pure-Kernel Lean 4 Targets):**
1. **All Odd Cycles:** $\mathrm{SR}_{\mathbb{F}}(C_{2k+1}) = k+1$ over every field $\mathbb{F}$.
2. **All Primal Powers $C_7^{\boxtimes d}$:** Paired with `MinrankLower.lean` ($\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes d}) \ge 3.5^d > \alpha(C_7^{\boxtimes d})$), **`SR_F(C_7^d) >= alpha(C_7^d) + 1`** over every field $\mathbb{F}$ (in particular `SR_F(C_7^2) >= 11`).
3. **New 4-Line Pigeonhole Proof of $\mathrm{minrk}_{\mathbb{F}}(C_5^2) \ge 6 \implies \mathrm{SR}_{\mathbb{F}}(C_5^2) \ge 6 > 5 = \vartheta(C_5^2)$:**  
   If $M = A B^\top$ fits $C_5^2$ with rank $5$, normalize $A|_{I_5} = B|_{I_5} = I_5$ on $I_5 = \{(k, 2k)\}_{k \in \mathbb{Z}_5}$. Every $v \notin I_5$ (`20` vertices) has **exactly `2` neighbors** $N_{I_5}(v)$ in $I_5$, forcing $A_{vk} B_{vk} \neq 0$ for some $k \in N_{I_5}(v)$. Inside each $N(I_5[k])$, every non-adjacent pair $u, v$ has $N_{I_5}(u) \cap N_{I_5}(v) = \{k\}$, so $0 = M_{uv} = A_{uk} B_{vk}$ makes $P_k := \{v \in N(I_5[k]) : A_{vk} B_{vk} \neq 0\}$ a clique in $N(I_5[k])$, giving $|P_k| \le \omega(N(I_5[k])) = 3$, whence $20 = |V \setminus I_5| \le \sum_{k=0}^4 |P_k| \le 15$, contradiction!

**Open $\delta = 1$ Boundary:** Settling whether $\mathrm{SR}_{\mathbb{F}}(C_7^2) = 11 < \vartheta(C_7)^2 = 11.007$ or $\ge 12$, constrained by `Theorem A`'s projective-line 2-coloring condition on non-edges of $G[S_u \cap S_v]$ (`40/40` non-edges of $C_7^2$ extend to `10`-ISs).

---

## 3. Function-Graph $K_{7/2}$-Coloring Lifting & Bounded-Doubleton Surgery

- **Homomorphism Duality & Local Gaps:** Any size-$M$ IS $S \subseteq C_7^d$ projects along axis $j$ to a multigraph of fibers `G_{d-1} -> C_7^c = K_{7/2}`. Axis-dependent exact fractional chromatic numbers already show tight local integrality gaps on `d3_33` (`ax=0,1: chi_f = 3.5`, `ax=2: 38/11 = 3.4545`) and `d4_108` (`ax=3: chi_f = 3.5`, `ax=2: < 3.49968`), with unconditional SDP gaps $\vartheta(G_{d-1}) > \alpha(C_7^{d-1})$ at $d = 2, 3, 4$ (`d4_108`: $\vartheta(G_3) = 34.821 > 33 = \alpha(C_7^3) > 32 = \alpha(G_3)$).
- **Function-Graph Benchmark:**
  - Exact $\alpha_{\text{func}}(C_7^2) = \mathbf{7}$, exact $\alpha_{\text{func}}(C_7^3) = \mathbf{33}$ (`OPTIMAL`), `d=4` locked at **`107`** across 3 seeds $\times$ 50 heavy LNS rounds (`107` vs `108` remains open globally).
  - Across **`130/130` audited `d=5` `367`-sets** (`126` Stage 20 + `seed_d5_367.txt` + `3` `TandonDataLower`), `0/130` are exact function graphs (`98–99.7%` singletons); on the `625`v 2-hop ball of `ref367`, pure-func caps at `366` vs `367` unconstrained.
  - **`d=6` & `d=7` Audit:** [`seed_d6_1109.txt`](file:///home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt) has `ax=5: |U|=710 {1:343, 2:335, 3:32}` (`32` triples) and `ax=0..4: |U|=1,097 {1:1,085, 2:12}`. Non-product doubleton surgery on `d6_1092` (`ax=2`, `|U|=1,050`, `42` doubletons) lifts the pure function graph **`1,050 -> 1,080`** (`D_1 = 0.137`, `1,084` trajectory) while bounded-doubleton LNS (`|fiber| <= 2`) holds `1,092` while compressing doubletons `42 -> 39` (`D_1 = 0.064`). Stage 12 `d7_3430_uncond` is **`100%` pure function graph on `6/7` axes (`3,430`v)**.

---

## 4. Closed Approaches (Do Not Re-Test)

1. **Multi-Stage Clos Routing (`R >= b`, `b=2` phase-locked, `b=4, R=3`):** General $R$-way Cayley Clos ceiling $7^{b-R}\prod_{i=1}^R \alpha(C_7^{a_i+1})$ seals ALL $R \ge b$ (`b=3, R=3 <= 27 < 33`); exact `b=2` unary-McCormick CP-SAT certifies `Split3` (`OPT = 100`) and `Split1` (`>= 101 INFEAS`) over `{0,1,2,3}^{49}`; non-Cayley rank-1 alternating CP-SAT caps at `<= 97`; triangle-free `b=4, R=3` caps at `28.34 << 108` (`Hoff = 179.31`).
2. **Continuous Leaky $\mathcal{P}_0$ Pareto Curve $\Delta^*(d, \vartheta^{-d})$:** Killed in 3 lines by the exact mixture $p_t = (1-t)p^{*\otimes d} + t\delta_0$ ($t = \vartheta^{-d/2}$), which satisfies $\|p_t\|_2^2 > \vartheta^{-d}$ yet **$\mathcal{L}_d(p_t) = 1 - \vartheta^{-d} < 1$** for ALL $d \ge 1$ (`d=1..4` exact-equality `L_d = 0.1348, 0.2855, 0.4355, 0.5688`). Note also the true $\mathcal{P}_0$ Fourier duality bijection is **$\times 2 \bmod 7$** (`{0,\pm 1,\pm 2} \mapsto \{0,\pm 2,\pm 3\}`), NOT $\times 3 \bmod 7$.
3. **Integer Čech Nerve `max m >= d + 1`:** Refuted on $\mathbb{Z}_7^d$ (`7`v / `8`v maximal IS in $C_7^2$ with `max m = 2 < 3`; `26`v in $C_7^3$ with `max m = 3 < 4`); nerve multiplicity $\ge d+1$ holds only on the half-integer continuous torus (radius `1.5`).
4. **`Fano < 0.6` Non-Product Discriminator:** Fails at $d \ge 6$ (`d6_1078_k2: 0.716`, `d6_1092: 0.940`, `d7_3430: 1.120`, `d7_3479: 1.253`) because $\bar{m} \sim 1.4^d$. Scale-invariant `m^2/CS - 1` (`0.106..0.138` vs `0.174..0.196`) and Wedge D's exact $(\Delta_1, \Delta_2)$ kernel `(1, 0.802, 0.357, 0)` strictly dominate.
