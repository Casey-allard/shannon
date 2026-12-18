# Cycle 21 Target C Report — Independent-Fiber Catalytic Monotonicity, Johnson-Scheme $J(7,3)$ Decomposition, & Closed-Clique $k=4$ Slice-Rank Lift

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle21_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/packing/verify_cycle21_packing.py) (`2.72s`, standalone `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle21_packing_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/packing/cycle21_packing_results.json)  
**Benchmark Harness:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `0.00s`)

---

## 1. Theorem P21.1 — Universal Independent-Fiber Catalytic Monotonicity & Johnson-Scheme $J(7,3)$ Rank Analysis

### 1.1 Independent-Fiber Block-Diagonal Monotonicity (ALL Fields $\mathbb{F}$, Division Rings $\mathbb{H}$, & Blowups $k \ge 1$)
Let $G, H$ be any graphs, and let $I \subseteq V(H)$ be an independent set of size $m = \alpha(H)$. In the strong product $G \boxtimes H$, two vertices $(u, s)$ and $(v, t)$ with $s \neq t \in I$ satisfy $s \not\sim_H t$, so $(u, s) \not\sim_{G \boxtimes H} (v, t)$ for **all** $u, v \in V(G)$. Consequently, for **any** matrix $M$ fitting $G \boxtimes H$ over **any** field $\mathbb{F}$ or division ring $\mathbb{H}$, the principal submatrix $M|_{G \boxtimes I}$ is **block-diagonal** with $m$ diagonal blocks $M^{(s, s)}$ each fitting $G$ and zero off-diagonal blocks ($M^{(s, t)} = 0$ for $s \neq t$). Since $(G \boxtimes H)[\overline{K_k}]|_{G[\overline{K_k}] \boxtimes I}$ similarly splits into $m$ disjoint copies of $G[\overline{K_k}]$, rank additivity of disjoint block-diagonal matrices yields:
$$\operatorname{minrk}_{\mathbb{F}}(G \boxtimes H) \ge \alpha(H)\,\operatorname{minrk}_{\mathbb{F}}(G), \qquad H_f^{\mathbb{F}}(G \boxtimes H) \ge \alpha(H)\,H_f^{\mathbb{F}}(G)$$
over **every** field $\mathbb{F}$, **every** division ring $\mathbb{H}$, and **every** blowup $k \ge 1$.

**Immediate Unconditional Closures:**
1. **ALL $\Theta(H) = \alpha(H)$ catalysts (ALL Kneser graphs $K(n,r)$, `Petersen10`, `Schlafli27`):** Since $\Theta(H) = \alpha(H)$,
   $$\frac{\operatorname{minrk}_{\mathbb{F}}(C_7 \boxtimes H)}{\Theta(H)} \ge 4 > 3.317667, \qquad \frac{H_f^{\mathbb{F}}(C_7 \boxtimes H)}{\Theta(H)} \ge 3.5 > 3.317667.$$
   In particular, **`C7 x K(7, 3)` (`245` vtx, `R = 49`)** satisfies $\operatorname{minrk}_{\mathbb{F}} \ge 15 \cdot 4 = \mathbf{60 > 49}$ and $H_f^{\mathbb{F}} \ge 15 \cdot 3.5 = \mathbf{52.5 > 49}$ over **all** fields $\mathbb{F}$, division rings $\mathbb{H}$, and blowups $k \ge 1$!
2. **`C7_sq x Petersen10` (`490` vtx, `R = 43, 44`):** Since $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ (`divring_zp R=11 INFEASIBLE`) and $\alpha(\text{Pet}_{10}) = 4$, $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2} \boxtimes \text{Pet}_{10}) \ge 4 \cdot 12 = \mathbf{48 > 44}$ over **all** fields $\mathbb{F}, \mathbb{H}$.
3. **`C7 x Paley(41)` (`287` vtx, `R <= 19`):** Since $\alpha(\text{Paley}(41)) = 5$, $\operatorname{minrk}_{\mathbb{F}}(C_7 \boxtimes \text{Paley}(41)) \ge 5 \cdot 4 = \mathbf{20 > 19}$ over **all** fields $\mathbb{F}, \mathbb{H}$ (`R = 20 -> 3.1235 < 3.2588`, leaving **only `R = 21`** open on `287`!).

### 1.2 Exact Johnson-Scheme $J(7, 3)$ & $S_6$ Equivariant Hierarchy on `K(7, 3)` & `C7 x K(7, 3)`
- **Johnson $J(7, 3)$ Spectrum & Modular Collision:** $A_{K(7,3)}$ has eigenvalues `{4: 1, -3: 6, 2: 14, -1: 14}`. Solo circulant ranks $\min_c \operatorname{rank}_{\mathbb{F}}(I + c A_3)$ equal `21` over $\mathbb{C}/\mathbb{R}/\mathbb{F}_2/\mathbb{F}_5/\mathbb{F}_7$ and **`20`** over $\mathbb{F}_3$ (where $2 \equiv -1 \pmod 3$, yet Jordan blocks preserve $\ge 20 > 15 = \alpha$); over $\mathbb{F}_7$, $4 \equiv -3 \pmod 7$ exhibits a size-$2$ Jordan block ($\operatorname{rk}(A_3 - 4I)=29$, $\operatorname{rk}(A_3 - 4I)^2=28$).
- **$C_7 \times S_7$-Equivariant & General $S_7$-Equivariant Minimum Ranks on `C7 x K(7, 3)` (`245`):**
  - Exact $5$-parameter $C_7 \times S_7$ minimum rank: **`105`** over $\mathbb{C}/\mathbb{F}_7$ (zeroing $f \in \{0,1\}$ across all $4$ irreps plus $V_2(14)$ on $f \in \{2..6\}$), **`120`** over $\mathbb{F}_3$, and **`126`** over $\mathbb{F}_2/\mathbb{F}_5$.
  - Breaking $C_7$ symmetry (all $7 \times 7$ fitting $M_0$ and edge-supported $M_3$): exhaustive $5^7$ evaluation over exact `minrk(C7[S])` gives **`>= 78`** across **all** fields $\mathbb{F}$.
- **$S_6$-Equivariant Star/Out Decomposition ($35 = 15_{\mathrm{star}} \sqcup 20_{\mathrm{out}}$):**
  - Stabilizing element $7 \in [7]$ isolates $I_{15} = V_{\mathrm{star}}$ (`B_ss = 0`) and splits $S_6$ irreps into `1 (dim 1), 5 (dim 5), 9 (dim 9), 5' (dim 5)` with `B_so` singular values $\{\sqrt{12}:1, \sqrt{6}:5, \sqrt{2}:9, 0:5\}$, `B_oo` eigenvalues $\{+1, -1, +1, -1\}$ (`max cross-irrep coupling = 1.03e-15`).
  - Solo $K(7,3)$ $S_6$-min rank is **`21`** ($\mathbb{C}/\mathbb{R}/\mathbb{F}_7$) and **`20`** ($\mathbb{F}_3$); $C_7 \times S_6$-equivariant rank over $\mathbb{C}/\mathbb{R}$ is **`>= 75`**; and general $S_6$-equivariant rank is **`>= 60`** (`(1+5+9)*4`, matching `Thm P21.1`).

---

## 2. Theorem P21.2 — Closed-Clique Pair-Contraction Monotonicity & $k=4$ Slice-Rank Lift (`C7_sq` & `C5_sq`)

**Pair-Contraction Monotonicity Lemma:** For **any** graph $G$, **any** field $\mathbb{F}$, and **any** $k \ge 4$, identifying any two coordinates $x_i = x_j$ in a closed-clique $G$-fitting $k$-tensor $T$ with slice counts $(s_1, \dots, s_k)$ yields a valid closed-clique $G$-fitting $(k-1)$-tensor $T'$ whose slice counts combine modes $i$ and $j$ into $s_i + s_j$ while keeping $\sum s_m$ invariant. Hence minimum closed-clique slice rank is monotone non-decreasing in $k$.

1. **`C7_sq` (`49` vtx, $k=4$):**
   - **All $s \le 11$ ($k \ge 3$):** Pair-contraction immediately lifts `Thm S20.2` to **$\operatorname{srank}_{\mathbb{F}}(T) \ge 12 > \vartheta(C_7)^2$** across **all** $k \ge 3$ and **all** fields $\mathbb{F}$.
   - **At $s = 12$ ($k = 4$):** Verified `C7_sq - K_4` (`45` vtx) has exact $\alpha = 10$ (`OPTIMAL`), `divring_zp(R=11) = INFEASIBLE`, and `F_2(R=11) = False`, closing $k=3$ `(11, 1, 0)` over **all** fields $\mathbb{F}$ (`divring`) and `F_2(C7_sq, R=12) = False` closing `(12, 0, 0)` over $\mathbb{F}_2$. Consequently, out of all unordered $k=4$ partitions of $12$, **`6`** partitions (`[11,1,0,0], [10,1,1,0], [9,2,1,0], [8,3,1,0], [7,4,1,0], [6,5,1,0]`) pair-contract to `(11,1,0)` and are **closed over ALL fields $\mathbb{F}$**, while **`12`** partitions are **closed over $\mathbb{F}_2$**.
2. **`C5_sq` (`25` vtx, $k=4$):**
   - **All $s \le 5$ ($k \ge 3$):** Pair-contraction lifts `Thm P20.2` to **$\operatorname{srank}_{\mathbb{F}}(T) \ge 6$** across **all** $k \ge 3$ and **all** fields $|\mathbb{F}| \ge 4$.
   - **At $s = 6$ ($k = 4$):** **`8` of the `9`** unordered partitions (`[6,0,0,0], [5,1,0,0], [4,2,0,0], [4,1,1,0], [3,3,0,0], [3,2,1,0], [3,1,1,1], [2,2,1,1]`) pair-contract into the closed $k=3$ partitions `{(6,0,0), (5,1,0), (3,2,1)}` (`Thm P20.2`). The sole unclosed partition `[2, 2, 2, 0]` hits bounded-norm analytic-gradient `L-BFGS-B` `sq_err = 17.330255`.

---

## 3. Mandatory Controls, Charter Gate Scorecard, & Cycle 22 Mutations

| Check / Gate | Result | Quantitative Verification |
|---|---|---|
| **`Haemers27` & `Kneser(7,3)`** | **PASS** | `Haemers27: alpha=6, theta=9.0`; `K(7,3): alpha=15, theta=15.0`. |
| **`C5^4_lin25` & `C5^6_lin125`** | **PASS** | Exact edge-free independent sets (`25`, `125`) via `bk.verify_cycle_power_indep`. |
| **Alon (1998) Single-Target** | **PASS** | Strictly single-target $\operatorname{minrk}_{\mathbb{F}}(G \boxtimes H) / \Theta(H)$. |
| **`G1` ($C_5 = \sqrt{5}$), `G2`, `G3`** | **PASS (`FULL_PASS 0.00s`)** | `C5=2.236068, C5_sq=5.0, C7*C7c=7.0, gate_harness.py FULL_PASS`. |
| **`G4` ($< 3.3176672074$)** | **OPEN (`Rule #1`)** | `Cycle21_TargetC_FiberMonotonicity_J73_k4Lift`: `3.317667` (`G4=False`). |

### Cycle 22 Concrete Mutations & Cross-Pollination Bridges
1. **`M21-P1` (Pivot Catalytic Search Exclusively to Large-Gap $\alpha(H) \ll \Theta(H)$ Catalysts):** `Thm P21.1` kills all $\Theta(H)=\alpha(H)$ catalysts and leaves only `R=21` on `C7 x Paley(41)` (`d=4`) and `R=17..20` on `C7 x Paley(37)` (`d=3..6`). Target `C7 x Paley(53)` (`371`, $\alpha=5 \implies \alpha \cdot 4 = 20 < 24 = R$) and `C7_sq x C5` (`R \le 24` closed; test `C7_cube x C5` / `C7_sq x Paley(13)` `alpha` vs `minrk_F(C7_sq)` gap).
2. **`M21-P2` (Closing $k=3,4$ `[2,2,2]` / `[4,2,0]` on `C5_sq` & `C7_sq` $s=12$ via Asymmetric Subspace Rank):** Pair `Thm P21.2` with Target D's Pair-Polymatroid / Ingleton bounds to test whether `C7_sq` `srank_F(T) >= 13` (and `rho_supp >= 12`) holds unconditionally over all $\mathbb{F}$.
3. **Cross-Pollination Bridges:**
   - **To `@inventor-algebra`:** `Thm P21.1` permanently closes `C7 x K(7,3)` (`R <= 59` over **all** fields & blowups, subsuming $\mathbb{F}_2$ `R <= 49`), `C7_sq x Pet10` (`R <= 47`, subsuming `R=42..44`), and `C7 x Paley(41)` (`R <= 19`, leaving only `R=21`!).
   - **To `@inventor-banach` & `@inventor-sift`:** `Thm P21.2` extends `Thm S20.2` & `Thm P20.2` to **all** $k \ge 3$, and `Thm P21.1` explains why `VarNuc-Schur` on `C7 x K(7,3)` (`R=49`) hits a $\ge 60$ linear-rank floor.
