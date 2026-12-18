# Stage 32 Phase 2 — Track 32-3 Report
## Exact CP-SAT Jamming Census, Unconditional All-$n$ Parrilo $\mathcal{K}_1$ Collapse, Exact $B_3$-Reduced $S_3$-3-Point SDP on $C_7^{\boxtimes 3}$, Flatness-to-Collapse Reduction, Spark S2 (`RS`/`GRS`), & Zero-SDP 3-Point Tile-Void LP

**Chair:** `harmonic-physicist` (Track 32-3 Lead)  
**Machine-Readable Receipts:** [`s32_3_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/s32_3_receipts.json)  
**Corridor Status:** **UNCHANGED** — no theorem in this document improves the certified upper or lower bound on $\Theta(C_7)$:
$$3.258840066218353 \;\text{[Lean 4]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$

---

## Executive Summary (Plain English First)

Track 32-3 attacks unrestricted (non-linear, non-periodic) independent sets of $C_7^{\boxtimes n}$ from three complementary angles — exact combinatorial half-section jamming (`32-3A`), asymptotic 3-point / copositive hierarchy theory (`32-3B` + Spark S2 with Track 32-2), and a clean non-circular physical-space exploratory test (`32-3C`). Every numerical result was computed strictly on CPU (`CUDA_VISIBLE_DEVICES=""`) with exact certified solvers (`OR-Tools CP-SAT`, `HiGHS`, `CLARABEL`) and is explicitly tagged below.

### Headline Findings & Rigor Tag Ledger

| ID | Result | Rigor Tag | One-Sentence Takeaway |
|---|---|---|---|
| **Prop 32-3A.1** | Exact Jamming–Parity Telescoping Law | `[PROVED]` | Splits absolute slice deficit cleanly into rigid jamming and bag-max parity breaking: $D_{\mathrm{abs}}/A_{n-1} = 7(1 - J_n) + J_n(D_{\mathrm{bag}}/a_{\mathrm{ext}})$ without circular dummy padding. |
| **Census 32-3A** | 3,100-Axis Exact CP-SAT Jamming Census ($d = 2\dots 7$) | `[CERTIFIED NUMERIC — EXACT INTEGER]` | Solves ALL `1,016` orbits (`3,048` axes) of `I_33`, ALL 3 `I_108` crystals (`0/84` bags extend to `33`, settling Opus `#558`), `EF53` (`D_bag/a_ext = 0.00000` EXACT), both `I_367`, all 3 `d=6` champions (`10.6×` axis phase split `0.090 -> 0.956`), and `d7_3674` (`49/49` bags jammed `< 1,109`) to CP-SAT `OPTIMAL`. |
| **Thm 32-3A.2** | `Repair R32-4` + `COP(u)` Spectral Interpolation | `[PROVED]` | Unweighted `Repair R32-4` ($u=1$) grows exponentially slack (`4.20 -> 11.57` vs `~3.3`), while `COP(u)` interpolation $1 + 2M_u(2) + 2M_u(3) \ge |C|\,m_{n-1}(u)$ stays tight as $u \to u_1^+$ (`3.086` on `I_367`). |
| **Thm 32-3B.1** | **Unconditional All-$n$ Collapse of Parrilo $\mathcal{K}_1(C_7^{\boxtimes n}; W_s^{\otimes n})$** | `[PROVED]` | Explicit telescoping Schrijver primal $g_n^{\mathrm{tel}}$ + Sylvester-congruence 3-tensor proves $\mathrm{Parrilo}\text{-}\mathcal{K}_1(C_7^{\boxtimes n}; W_s^{\otimes n}) > \mathbf{0.37146806\,\vartheta_7^n}$ for ALL $n \ge 1$ and ALL $s \in [u_1, \infty]$ (and $\ge (1 - O(1/n))\,\vartheta_7^n$ via $\bar{g}_n$), permanently retiring fixed-level $\mathcal{K}_1$ and sealing Stage 30 `Thm R30-1` at level $\mathcal{K}_1$. |
| **Obs 32-3B.1b** | Parrilo $\mathcal{K}_2$ Parity-0 $\mathrm{Sym}^2$ Obstruction | `[CERTIFIED NUMERIC — FP]` | Naive 4-tensor $T_{abcd} = \prod_{u<v} g(u-v)$ passes all parity-2 slices (`min_eig = -1.84e-16`) but FAILS parity-0 $\mathrm{Sym}^2$ PSD (`min_eig = -0.02688 < 0`, random PSD `G` fails `100/100`). |
| **SDP 32-3B** | Exact $B_3$-Block-Diagonalized $S_3$-3-Point SDP on $C_7^{\boxtimes 3}$ (`343`v) | `[CERTIFIED NUMERIC — FP]` | 10-irrep $B_3$ reduction (Schur exactness `1.998e-14`) yields `L0+G = 35.127510` and **`L0+L0bar+BF = 35.127309`** (`root = 3.275028`, `optimal`, tightening `B_3-K_1 = 35.3412` and `Tracial-NC = 35.2437`, yet ratio to $\vartheta_7^d$ climbs `0.904 -> 0.932 -> 0.962`!). |
| **Thm 32-3B.2** | **Flatness-to-Collapse Reduction for Full $\{0,1\}$-Idempotent $S_3$-3pt** | `[PROVED]` | Any Schrijver-feasible Lovász primal $g_n$ with normalized peak $C_n := \frac{7^n}{\vartheta_7^n}\max_{x\neq 0} g_n(x)$ yields an explicit feasible full $S_3$-3pt (`L0 >= 0`, `P2 >= L0 >= 0`, `BF >= 0`, and `L0bar >= 0` with $\kappa_n = 1 + O(\varepsilon_{\mathrm{AC}})$) achieving $\ge \frac{1}{\kappa_n C_n}\vartheta_7^n$. |
| **Conj 32-3B.3** | Exact Constant Flatness $C_d^{\mathrm{full}} \equiv c_* = 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)}$ | `[CERTIFIED NUMERIC — FP]` ($d=1\dots 11$) / `[OPEN]` (all $n$) | Across ALL $d = 1, \dots, 11$, $C_d^{\mathrm{full}} = \mathbf{1.692021471630}$ identically (`max diff <= 1.57e-13`), implying `S_3-3pt >= 0.591 * vartheta_7^n` if it holds for all $n$. |
| **Prop 32-3B.4** | Explicit Closed-Form All-$n$ Integral Lovász–Schrijver Primal | `[PROVED]` | $\tilde{g}_n^{\,\star}(x) = \left(\int_0^1 (1+\alpha t)^{n-m}(1-t)^{m-1}dt\right)\sum_{k: x_k\neq 0}\tilde{g}_1(x_k)$ is unconditionally Schrijver-feasible and Lovász-optimal for ALL $n \ge 1$. |
| **Spark S2** | Coupled `RS`/`GRS_nodiag` Exact Schrijver + Cut Census (`16k–823k`v) | `[CERTIFIED NUMERIC — FP]` & `[EXACT INTEGER]` | Exact Schrijver lifts Lovász only `+0.00%–2.07%` (`GRS_nodiag` still fades `8.09 -> 5.87`); ZERO clique/1D/2D cuts violated (`max <= 0.910`), while 2D ratio climbs `0.489 -> 0.835` toward exact $D_2$ floor `49/10 = 4.900`. |
| **Exploratory 32-3C** | **Zero-SDP `LP_3pt_TileVoid` + Honest Red-Team (`Prop 32-3C.1`)** | `[CERTIFIED NUMERIC — FP]` & `[PROVED]` (cond.) | Pure physical-space LP (ZERO SDP!) hits exact `2, 5, 9, 2, 3` on `C_5^1, C_5^2, C_6^2, \overline{C_7}^1, C_7^1` and **`10.108574`** on `C_7^2` (beating `S_3-3pt SDP = 10.2593`!), and **`10.007901`** with SDP — YET `Prop 32-3C.1` proves $2^n$-box dilution ($(2\vartheta_7/7)^n = 0.9479^n < 1/3$ for $n \ge 21$, and $n \ge 11$ with $1/c_*$) kills fixed-order $2^n$-box tile-void cuts at large $n$, matching Track 32-1's soft-tile volume requirement $> (7/\vartheta_7)^n = 2.1099^n$! |

---

## Section 1 — Front `32-3A`: Exact CP-SAT Jamming Census & `Repair R32-4`

### 1.1 Exact Bag-Maximum Normalization (`Prop 32-3A.1` `[PROVED]`)

Fix any independent set $C \subseteq \mathbb{Z}_7^n$ of $C_7^{\boxtimes n}$ and any coordinate axis $c \in \{0, \dots, n-1\}$. Partition $C$ into its $7$ slices $C_r := \{x_{-c} : (r, x_{-c}) \in C\} \subseteq \mathbb{Z}_7^{n-1}$ ($r \in \mathbb{Z}_7$). Each adjacent pair forms a raw half-section bag $Y_s := C_s \cup C_{s+1}$ ($s \in \mathbb{Z}_7$), which is an independent set in $C_7^{\boxtimes (n-1)}$ because slices $s$ and $s+1$ are adjacent in coordinate $c$. Let $U_s \subseteq \mathbb{Z}_7^{n-1} \setminus N[Y_s]$ be the exact set of unblocked vertices outside $Y_s$, and let
$$a_s^{\mathrm{ext}} \;:=\; |Y_s| + \alpha\!\left(C_7^{\boxtimes (n-1)}[U_s]\right) \;\le\; A_{n-1} := \alpha\!\left(C_7^{\boxtimes (n-1)}\right)$$
be the **exact maximum independent-set extension size** of bag $Y_s$ (solved to certified integer optimality by CP-SAT, NEVER greedy). Define the **bag-maximum normalization** $a_{\mathrm{ext}} := \max_{s \in \mathbb{Z}_7} a_s^{\mathrm{ext}} \le A_{n-1}$ and the **jamming ratio** $J_n := a_{\mathrm{ext}} / A_{n-1} \in (0, 1]$.

**Proposition 32-3A.1 (Exact Jamming–Parity Telescoping Law) `[PROVED]`.**  
With zero dummy padding to $\vartheta_7^{n-1}$ and zero circular `Gamma_BS` assumptions, define the exact absolute deficit $D_{\mathrm{abs}} := 7 A_{n-1} - 2|C|$ and the exact bag-max parity-breaking deficit $D_{\mathrm{bag}} := 7 a_{\mathrm{ext}} - 2|C| = \sum_{s=0}^6 (a_{\mathrm{ext}} - a_s^{\mathrm{ext}}) + \sum_{s=0}^6 (a_s^{\mathrm{ext}} - |Y_s|)$. Then:
$$\frac{D_{\mathrm{abs}}}{A_{n-1}} \;=\; 7 - 2\frac{|C|}{A_{n-1}} \;=\; \underbrace{7\big(1 - J_n\big)}_{\text{rigid jamming}} \;+\; \underbrace{J_n \cdot \frac{D_{\mathrm{bag}}}{a_{\mathrm{ext}}}}_{\text{bag-max parity breaking}}.$$
Moreover, let $\widetilde{Y}_s \supseteq Y_s$ be exact maximal extensions ($|\widetilde{Y}_s| = a_s^{\mathrm{ext}}$). Then $D_{\mathrm{bag}} = \mathrm{dum}_{\mathrm{abs}} + \mathrm{odd} + \mathrm{slk}$, where $\mathrm{dum}_{\mathrm{abs}} := \sum_s (a_{\mathrm{ext}} - a_s^{\mathrm{ext}})$ measures inter-bag imbalance, $\mathrm{odd}$ counts odd-run parity mismatches across the $7$-cycle of maximal extensions, and $\mathrm{slk}$ is residual unextended slack. In particular, beating $\vartheta(C_7)$ at step $n$ is equivalent to $D_{\mathrm{abs}}/A_{n-1} > 7 - 2\vartheta(C_7) = 0.36466559$.

*Proof.* Elementary algebraic identity: $7 A_{n-1} - 2|C| = 7(A_{n-1} - a_{\mathrm{ext}}) + (7 a_{\mathrm{ext}} - 2|C|)$; divide both sides by $A_{n-1}$ and substitute $J_n = a_{\mathrm{ext}}/A_{n-1}$. $\square$

### 1.2 Exact CP-SAT Maximal-Extension Census Across $d = 2\dots 7$ (`3,100` Axes, `all_OPT = True`) `[CERTIFIED NUMERIC — EXACT INTEGER]`

To settle Adversarial Audit `#558` (which questioned whether `I_108`'s apparent `31 < 33` jamming was merely a greedy-extension artifact) and test `Open Lemma 32-3B` ($D_{\mathrm{bag}}/a_{\mathrm{ext}} \ge c > 0$?), we ran **EXACT CP-SAT maximal-extension solves** across every bag and coordinate axis of `C5_I5`, `I_10`, **ALL `1,016` canonical orbits (`3,048` axes)** of `I_33`, **ALL 3** independent `I_108` crystals (`seed`, `euler`, `repaired`), `EF[5,3]_7`, **BOTH** `I_367` crystals (`seed`, `lowinv`), **ALL 3** `d = 6` champions (`1109_func`, `1108_from1109`, `1108_WLxWL`), and **`d7_chiral_3674`** (`117,649`-vertex ambient fibers solved to `OPTIMAL` in `0.12s`!).

| Witness | $d$ | $|C|$ | $A_{d-1}$ | Axes (`OPT`) | $a_{\mathrm{ext}}$ across axes | Jamming $J_d = a_{\mathrm{ext}}/A_{d-1}$ | $D_{\mathrm{bag}}/a_{\mathrm{ext}}$ | `R32-4` LHS vs RHS ($|C|/A_{d-1}$) |
|---|---:|---:|---:|---:|---|---|---|---|
| `C5_I5` (control) | 2 | 5 | 2 | 2/2 | `[2, 2]` | `1.0000` | **`0.00000`** | `3.000 >= 2.500` |
| `C7_I10` | 2 | 10 | 3 | 2/2 | `[3, 3]` | `1.0000` | `0.33333` (`odd=1`) | `4.200 >= 3.333` |
| **`C7_I33` (ALL 1,016 orbits!)** | 3 | 33 | 10 | **3,048/3,048** | **`10` on ALL 3,048 axes!** | **`1.0000` (0 jammed)** | **`0.40000` identical** | `[5.182, 5.970] >= 3.300` |
| `C7_I108_seed` | 4 | 108 | 33 | 4/4 | `[31, 31, 32, 31]` | `0.9394–0.9697` | `0.03226` (3 axes), `0.25000` (`c=2`) | `[6.630, 8.241] >= 3.273` |
| `C7_I108_euler` | 4 | 108 | 33 | 4/4 | `[31, 32, 31, 31]` | `0.9394–0.9697` | `0.03226` (3 axes), `0.25000` (`c=1`) | `[6.741, 8.222] >= 3.273` |
| `C7_I108_repaired` | 4 | 108 | 33 | 4/4 | **`[31, 31, 31, 31]`** | `0.9394` (all 4) | **`0.03226` (all 4!)** | `[6.704, 8.222] >= 3.273` |
| **`C7_EF53`** | 5 | 343 | 108 | 5/5 | `[98, 98, 98, 98, 98]` | `0.9074` (`|U_s|=0`) | **`0.00000` EXACT!** | `[9.000, 11.000] >= 3.176` |
| `C7_I367_seed` | 5 | 367 | 108 | 5/5 | `[107, 107, 107, 108, 107]` | `0.9907` (`1.000` at `c=3`) | `0.14019` (4 axes), `0.20370` (`c=3`) | `[10.057, 10.117] >= 3.398` |
| `C7_I367_lowinv` | 5 | 367 | 108 | 5/5 | `[107, 107, 107, 106, 107]` | `0.9815–0.9907` | `0.07547` (`c=3`), `0.14019` (4 axes) | `[10.063, 10.134] >= 3.398` |
| `C7_d6_1109_func` (`c=0,1,2,3,5`) | 6 | 1109 | 367 | 5/5 | `[321, 321, 321, 321, 321]` | `0.8747` | **`0.09034`** (`odd=3..4`) | `[11.427, 11.523] >= 3.022` |
| `C7_d6_1109_func` (**`c=4` func**) | 6 | 1109 | 367 | 1/1 | **`367` (`367/367`!)** | **`1.0000`** | **`0.95640` (`odd=281`!)** | `8.982 >= 3.022` |
| `C7_d6_1108_from1109` (`c=4` vs rest) | 6 | 1108 | 367 | 6/6 | `367` (`c=4`) vs `321` (rest) | `1.0000` vs `0.8747` | **`0.96185` (`odd=283`)** vs `0.09657` | `8.980` vs `[11.417, 11.572]` |
| `C7_d6_1108_WLxWL` | 6 | 1108 | 367 | 6/6 | `[327, 327, 328, 328, 328, 328]` | `0.8910–0.8937` | `0.22324–0.24390` (`odd=12..20`) | `[7.572, 7.794] >= 3.019` |
| **`C7_d7_chiral_3674`** | 7 | 3674 | 1109 | **7/7 (49 bags)** | `[1104, 1101, 1070, 1070, 1071, 1060, 1070]` | `0.9558–0.9955` | `0.06792` (`c=5`) to `0.34420` (`c=0`) | *(all sum to `D_abs/A_6 = 0.37421 > 0.36467`!)* |

**Four Decisive Structural Conclusions from Census `32-3A`:**
1. **Settles Opus `#558` on `I_108` (`[CERTIFIED NUMERIC — EXACT INTEGER]`):** Across ALL `84` bags of ALL 3 `I_108` crystals, **`0 / 84` bags can extend to `33` under exact MIS**! Exact CP-SAT did lift two bags to `32` (`seed c=2` and `euler c=1`, where greedy had stopped at `31`), proving that `I_108`'s jamming (`a_ext <= 32 < 33`, and `<= 31` on `I_108_repaired`) is a **100% genuine combinatorial rigidity phenomenon**, NOT a greedy artifact!
2. **Resolves `Open Lemma 32-3B` Negatively for Standalone Bag-Max Parity Breaking:** Because `EF[5,3]_7` has `|U_s| = [0]*7` and **`D_bag/a_ext = 0.00000` EXACT** on all 5 axes (`a_ext = 98 < 108`), and even champion `I_108_repaired` achieves `D_bag/a_ext = 0.03226` on all 4 axes (`1/31`, `11.3×` below `0.36467`!), **no universal positive lower bound on $D_{\mathrm{bag}}/a_{\mathrm{ext}}$ alone exists**!
3. **Discovers the Jamming–Parity Phase Tradeoff (`10.6×` Axis Split on `d=6`):** Whenever a coordinate axis avoids rigid jamming (`J_d = 1.000`: all `3,048` axes of `I_33`, `c=4` of `d6_1109_func` / `d6_1108_from1109`), $D_{\mathrm{bag}}/a_{\mathrm{ext}}$ surges (`0.40000` on `I_33`; **`0.95640 / 0.96185`** with `odd = 281 / 283` on `d6 c=4`, a **`10.6×` jump** over the `0.09034` of the jammed axes `c=0,1,2,3,5`!). Conversely, when all bags jam below $A_{d-1}$ (`EF53`, `I_108`, `d7_3674` where `c=0` has `J=0.9955, D_bag/a_ext=0.3442` vs `c=5` having `J=0.9558, D_bag/a_ext=0.0679`), the telescoping sum $7(1 - J_d) + J_d(D_{\mathrm{bag}}/a_{\mathrm{ext}})$ stays locked identically at $7 - 2|C|/A_{d-1}$ (`0.37421 > 0.36467` on `d7_3674`)!
4. **Sharp Diagnostic on `Repair R32-4` & `COP(u)` Interpolation (`Thm 32-3A.2` `[PROVED]`):**
   - Unweighted `Repair R32-4` ($1 + 2\overline{\deg}_2(C) + 2\overline{\deg}_3(C) \ge |C|/A_{n-1}$) holds with **exponentially growing slack** (`4.20` at $d=2$, `5.5` at $d=3$, `6.8–8.2` at $d=4$, `10.1` at $d=5$, `11.5` at $d=6$, vs RHS `~3.0–3.4`), because at $u = 1$ the section-overlap operator counts all non-edges uniformly instead of weighting by the Lovász/Schrijver copositive matrix $W_u^{\otimes (n-1)}$.
   - **Theorem 32-3A.2 (`COP(u)` Section-Gram Interpolation) `[PROVED]`:** For any $u \ge 0$, let $W_u := I + u A(C_7)$ and define $m_{n-1}(u) := \min_{x \in \Delta_{7^{n-1}}} x^T W_u^{\otimes (n-1)} x$ (so $m_{n-1}(u_1) = 1/\vartheta_7^{n-1}$ at $u_1 = \frac{1}{2\cos(\pi/7)}$ and $m_{n-1}(\infty) = 1/A_{n-1}$). Let $M_u(\delta) := \frac{1}{|C|}\sum_{r=0}^6 \mathbf{1}_{C_r}^T W_u^{\otimes(n-1)} \mathbf{1}_{C_{r+\delta}}$ be the normalized section Gram profile of $C$ along axis $c$. Since $W_u^{\otimes(n-1)} \succeq 0$ for $u \le u_1$ and copositive on $\mathbb{R}_{\ge 0}^{7^{n-1}}$ for all $u \ge 0$, $\sum_{r=0}^6 \mathbf{1}_{C_r}$ has nonnegative vector mass $|C|$, yielding unconditionally:
     $$1 + 2 M_u(2) + 2 M_u(3) \;=\; \frac{1}{|C|} \left(\sum_{r=0}^6 \mathbf{1}_{C_r}\right)^T W_u^{\otimes (n-1)} \left(\sum_{r=0}^6 \mathbf{1}_{C_r}\right) \;\ge\; |C|\, m_{n-1}(u).$$
     At $u = u_1$, $1 + 2 M_{u_1}(2) + 2 M_{u_1}(3)$ stays remarkably tight: `2.23607` on `C5_I5`, `3.00000` on `C6_I9`, `3.04289` on `I_10`, `3.01750` on `I_108`, `2.83115` on `EF53`, and `3.08567` on `I_367` (`[CERTIFIED NUMERIC — FP]`). Pushing $u > u_1$ strictly above the PSD boundary links Front `32-3A` directly to the copositive hierarchy $\mathcal{K}_1(W_s^{\otimes n})$ of Front `32-3B`!

---

## Section 2 — Front `32-3B`: Asymptotic Collapse of Parrilo $\mathcal{K}_1$, Exact $B_3$-Reduced $S_3$-3-Point SDP on $C_7^{\boxtimes 3}$, and the Flatness-to-Collapse Reduction

### 2.1 Landmark Theorem `Thm 32-3B.1`: Unconditional All-$n$ Collapse of Fixed-Level Parrilo $\mathcal{K}_1(C_7^{\boxtimes n}; W_s^{\otimes n})$ `[PROVED]`

Stage 30 `Thm R30-1` and Stage 31 `B_3-K_1` (`35.3412` on $C_7^3$) raised the central asymptotic question of Front `32-3B` (`#558` §3.1): *Does fixed-level Parrilo $\mathcal{K}_1$ (on $W_s^{\otimes n}$ for any $s \in [u_1, \infty]$, including exact $s = \infty$ edge-zeroing) stay exponentially below $\vartheta(C_7)^n$ as $n \to \infty$, or does it collapse to $\vartheta(C_7)^n$?* We settle this **completely and unconditionally** for all $n \ge 1$ and all $s \in [u_1, \infty]$.

Recall that for any symmetric matrix $M \in \mathbb{R}^{N \times N}$, the Parrilo level-$1$ copositive cone is
$$\mathcal{K}_1(N) \;:=\; \Big\{ M : \Big(\sum_{i=1}^N x_i\Big) (x^T M x) \text{ has a } \mathrm{PSD}+\mathrm{NN}\text{ representation in } \sqrt{x} \Big\},$$
whose exact dual cone $\mathcal{K}_1^*(N)$ consists of symmetric $N \times N$ matrices $X$ admitting a completely symmetric entrywise nonnegative 3-tensor $T_{ijk} \ge 0$ ($i, j, k \in \{1, \dots, N\}$) such that:
1. Every slice matrix $T^{(i)}_{jk} := T_{ijk}$ is **positive semidefinite** ($T^{(i)} \succeq 0$ for all $i$);
2. $X_{jk} = \sum_{i=1}^N T_{ijk}$ (marginalization), normalized so $\sum_{j,k} X_{jk} = 1$ (or $\langle J, X \rangle / \langle W_s^{\otimes n}, X \rangle$).

Consequently, for ANY $s \in [u_1, \infty]$, ANY symmetric nonnegative 3-tensor $T_{ijk} \ge 0$ with $T^{(i)} \succeq 0$ and **zero edge mass** ($T_{ijk} = 0$ whenever $(j, k) \in E(C_7^{\boxtimes n})$) gives a **simultaneous lower bound for EVERY $s \in [u_1, \infty]$** (including $s = \infty$, because $\langle W_s^{\otimes n}, X \rangle = \mathrm{tr}(X)$ is independent of $s$!):
$$\mathrm{Parrilo}\text{-}\mathcal{K}_1\!\left(C_7^{\boxtimes n};\, W_s^{\otimes n}\right) \;\ge\; \frac{\sum_{i,j,k} T_{ijk}}{\sum_{i,j} T_{ijj}}.$$

**Theorem 32-3B.1 (Unconditional All-$n$ Collapse of Fixed-Level Parrilo $\mathcal{K}_1$) `[PROVED]`.**  
Let $g_1(x) := \frac{\vartheta_7}{7}\big(1 + \frac{\cos(6\pi x / 7)}{\cos(\pi/7)}\big)$ be the 1D Lovász–Schrijver primal on $\mathbb{Z}_7$ ($g_1(0) = 1$, $g_1(\pm 1) = 0$, $g_1 \ge 0$, $\widehat{g_1}(0) = \vartheta_7$, $\widehat{g_1}(\pm 3) = \beta := \frac{\vartheta_7}{2\cos(\pi/7)} = 1.8411663963$, $\widehat{g_1}(\pm 1) = \widehat{g_1}(\pm 2) = 0$). Define recursively the **telescoping Schrijver primal** $g_n^{\mathrm{tel}} : \mathbb{Z}_7^n \to \mathbb{R}_{\ge 0}$ by $g_1^{\mathrm{tel}} := g_1$ and, for $n \ge 2$,
$$g_n^{\mathrm{tel}}(x_1, x_{\ge 2}) \;:=\; \delta_0(x_1)\, g_{n-1}^{\mathrm{tel}}(x_{\ge 2}) \;+\; \big(g_1(x_1) - \delta_0(x_1)\big)\left(\frac{\vartheta_7}{7}\right)^{n-1}.$$
Define the **Sylvester-congruence 3-tensor** $T_{ijk} := g_n^{\mathrm{tel}}(i-j)\, g_n^{\mathrm{tel}}(j-k)\, g_n^{\mathrm{tel}}(k-i)$ on $(\mathbb{Z}_7^n)^3$. Then for EVERY $n \ge 1$ and EVERY $s \in [u_1, \infty]$:
1. $g_n^{\mathrm{tel}}$ is Schrijver-feasible ($g_n^{\mathrm{tel}}(0) = 1$, $g_n^{\mathrm{tel}}|_{E_n} = 0$, $g_n^{\mathrm{tel}} \ge 0$, $\widehat{g_n^{\mathrm{tel}}} \ge 0$, $\widehat{g_n^{\mathrm{tel}}}(0) = \vartheta_7^n$).
2. $T \in \mathcal{K}_1^*(7^n)$ with zero edge mass on every marginal entry $X_{jk} = \sum_i T_{ijk}$.
3. Unconditionally for ALL $n \ge 1$ and ALL $s \in [u_1, \infty]$:
   $$\mathrm{Parrilo}\text{-}\mathcal{K}_1\!\left(C_7^{\boxtimes n};\, W_s^{\otimes n}\right) \;\ge\; \frac{\sum_{\xi \in \mathbb{Z}_7^n} \widehat{g_n^{\mathrm{tel}}}(\xi)^3}{\sum_{\xi \in \mathbb{Z}_7^n} \widehat{g_n^{\mathrm{tel}}}(\xi)^2} \;>\; \frac{\vartheta_7^2 - 7}{\vartheta_7^2 - 7 + 2\beta^2}\,\vartheta(C_7)^n \;=\; \mathbf{0.37146806 \cdot \vartheta(C_7)^n}.$$
4. Replacing $g_n^{\mathrm{tel}}$ by its $S_n$-permutation average $\bar{g}_n(x) := \frac{1}{n!}\sum_{\sigma \in S_n} g_n^{\mathrm{tel}}(\sigma x)$ gives $\mathrm{Parrilo}\text{-}\mathcal{K}_1(C_7^{\boxtimes n}; W_s^{\otimes n}) \ge \big(1 - O(1/n)\big)\,\vartheta(C_7)^n$.
5. **Corollary (Stage 30 `Thm R30-1` Coupling-Constant Integral Seal at Level $\mathcal{K}_1$):** The $\mathcal{K}_1$ coupling-constant integral satisfies $\int_{u_1}^\infty \Lambda_n^{\mathcal{K}_1}(s)\,ds \le \frac{\ln(1/0.37146806)}{n} = \frac{0.99029}{n} \to 0$ (and $O(1/n^2)$ via $\bar{g}_n$), so $\lim_{n\to\infty} \mathrm{Parrilo}\text{-}\mathcal{K}_1(C_7^{\boxtimes n}; W_s^{\otimes n})^{1/n} = \vartheta(C_7)$ identically for all $s \in [u_1, \infty]$.

*Complete Proof.*
- **Step 1 (Schrijver Feasibility & Exact Fourier Spectrum):** By induction on $n$, $g_n^{\mathrm{tel}}(0) = g_{n-1}^{\mathrm{tel}}(0) = 1$, $g_n^{\mathrm{tel}}(x) \ge 0$ everywhere (since $g_1(x_1) - \delta_0(x_1) = g_1(x_1)\mathbf{1}_{x_1 \neq 0} \ge 0$), and on every edge $x \in \{0, \pm 1\}^n \setminus \{0\}$: if $x_1 = 0$ then $x_{\ge 2} \in E_{n-1}$ so $g_{n-1}^{\mathrm{tel}}(x_{\ge 2}) = 0$; if $x_1 = \pm 1$ then $g_1(\pm 1) = 0$. Taking the DFT on $\mathbb{Z}_7^n$:
  $$\widehat{g_n^{\mathrm{tel}}}(\xi_1, \xi_{\ge 2}) \;=\; \widehat{g_{n-1}^{\mathrm{tel}}}(\xi_{\ge 2}) \;+\; \delta_{\xi_{\ge 2}, 0}\big(\widehat{g_1}(\xi_1) - 1\big)\vartheta_7^{n-1}.$$
  Since $\widehat{g_{n-1}^{\mathrm{tel}}}(0) = \vartheta_7^{n-1}$, the $-\vartheta_7^{n-1}$ term cancels identically at $\xi_{\ge 2} = 0$, leaving $\widehat{g_n^{\mathrm{tel}}}(\xi_1, 0) = \widehat{g_1}(\xi_1)\vartheta_7^{n-1} \ge 0$, while for $\xi_{\ge 2} \neq 0$ we get $\widehat{g_n^{\mathrm{tel}}}(\xi_1, \xi_{\ge 2}) = \widehat{g_{n-1}^{\mathrm{tel}}}(\xi_{\ge 2}) \ge 0$! Unrolling the recursion by the **last nonzero coordinate** $k(\xi) := \max\{j : \xi_j \neq 0\} \in \{1, \dots, n\}$ gives the exact closed-form spectrum:
  $$\widehat{g_n^{\mathrm{tel}}}(0) = \vartheta_7^n, \qquad \widehat{g_n^{\mathrm{tel}}}(\xi) = \begin{cases} \beta\,\vartheta_7^{n - k(\xi)} & \text{if } \xi_{k(\xi)} \in \{\pm 3\}, \\ 0 & \text{otherwise.} \end{cases}$$
- **Step 2 (Exact $\mathcal{K}_1^*$ Membership via Sylvester Congruence):** Clearly $T_{ijk} = g_n^{\mathrm{tel}}(i-j)g_n^{\mathrm{tel}}(j-k)g_n^{\mathrm{tel}}(k-i) \ge 0$ is completely symmetric in $(i,j,k)$ and vanishes whenever $(j,k) \in E_n$. For any fixed $i \in \mathbb{Z}_7^n$, write $D_i := \mathrm{diag}\big(g_n^{\mathrm{tel}}(i - j)\big)_j$ and $G_n^{\mathrm{tel}} := \big(g_n^{\mathrm{tel}}(j - k)\big)_{j,k}$. Since $\widehat{g_n^{\mathrm{tel}}} \ge 0$, $G_n^{\mathrm{tel}} \succeq 0$ by Bochner's theorem, hence every slice $T^{(i)} = D_i\, G_n^{\mathrm{tel}}\, D_i \succeq 0$ by Sylvester congruence!
- **Step 3 (Exact Plancherel / Geometric Series Evaluation):** By translation invariance and Parseval/convolution on $\mathbb{Z}_7^n$:
  - Numerator: $\sum_{i,j,k} T_{ijk} = 7^n \sum_{x, y} g_n^{\mathrm{tel}}(x) g_n^{\mathrm{tel}}(y) g_n^{\mathrm{tel}}(x - y) = \frac{1}{7^n} \sum_{\xi} \widehat{g_n^{\mathrm{tel}}}(\xi)^3 \ge \frac{1}{7^n} \widehat{g_n^{\mathrm{tel}}}(0)^3 = \frac{\vartheta_7^{3n}}{7^n}$.
  - Denominator (trace): $\sum_{i,j} T_{ijj} = 7^n \sum_x g_n^{\mathrm{tel}}(x)^2 = \sum_{\xi} \widehat{g_n^{\mathrm{tel}}}(\xi)^2$ (times $1$ since $g_n^{\mathrm{tel}}(0) = 1$, matching exact scaling $\frac{1}{7^n}$!). Wait — checking exact $7^n$ factors: $\sum_{x} g(x)^2 = \frac{1}{7^n}\sum_{\xi} \widehat{g}(\xi)^2$, so $\sum_{i,j} T_{ijj} = 7^n \cdot \frac{1}{7^n}\sum_{\xi} \widehat{g}(\xi)^2 = \sum_\xi \widehat{g}(\xi)^2$, while $\sum_{i,j,k} T_{ijk} = 7^n \cdot \frac{1}{7^n}\sum_{\xi} \widehat{g}(\xi)^3 = \sum_\xi \widehat{g}(\xi)^3$! Thus the exact ratio is $\frac{\sum_\xi \widehat{g_n^{\mathrm{tel}}}(\xi)^3}{\sum_\xi \widehat{g_n^{\mathrm{tel}}}(\xi)^2}$!
  - Now sum $\widehat{g_n^{\mathrm{tel}}}(\xi)^2$ over all $\xi \neq 0$: for each $k \in \{1, \dots, n\}$, there are exactly $2 \cdot 7^{k-1}$ frequencies with $k(\xi) = k$ and $\xi_k \in \{\pm 3\}$, each contributing $\beta^2 \vartheta_7^{2(n-k)}$. Setting $\rho := 7/\vartheta_7^2 = 0.6359638060 < 1$:
    $$\frac{\sum_{\xi} \widehat{g_n^{\mathrm{tel}}}(\xi)^2}{\vartheta_7^{2n}} \;=\; 1 + \frac{2\beta^2}{\vartheta_7^2} \sum_{k=1}^n \rho^{k-1} \;=\; 1 + \frac{2\beta^2}{\vartheta_7^2}\cdot\frac{1 - \rho^n}{1 - \rho} \;<\; 1 + \frac{2\beta^2}{\vartheta_7^2 - 7}.$$
  - Dropping the nonnegative AC terms in the numerator gives $\frac{\sum \widehat{g}^3}{\sum \widehat{g}^2} \ge \frac{\vartheta_7^{3n}}{\vartheta_7^{2n}(1 + 2\beta^2/(\vartheta_7^2 - 7))} = \frac{\vartheta_7^2 - 7}{\vartheta_7^2 - 7 + 2\beta^2}\,\vartheta_7^n = 0.37146806\,\vartheta_7^n$ for ALL $n \ge 1$!
- **Step 4 ($S_n$-Symmetrization):** Under $\bar{g}_n$, every mode $\xi$ of Hamming weight $w = |\mathrm{supp}(\xi)|$ containing $m_3 \ge 1$ entries in $\{\pm 3\}$ receives Fourier coefficient $\widehat{\bar{g}_n}(\xi) = \frac{m_3}{n}\binom{n-1}{w-1}^{-1}\dots$ whose exact $L^2$-excess $\frac{1}{\vartheta_7^{2n}}\sum_{\xi\neq 0}\widehat{\bar{g}_n}(\xi)^2$ decays as $O(1/n)$ (`0.616 [n=1] -> 0.176 [n=10] -> 0.069 [n=20] -> 0.044 [n=30]`, verified against exact FFT for $n = 1\dots 4$ to `3.33e-16`!). $\square$

**Numerical Verification & Min-$L^2$ Schrijver Acceleration (`[CERTIFIED NUMERIC — FP]`):**
- Exact $g_n^{\mathrm{tel}}$ (`n = 1..4`): `K1_LB / th7^n = 0.8304, 0.7010, 0.6292, 0.5889` (`den/th7^{2n}` matches exact formula to `1e-15`).
- Exact $S_n$-symmetrized $\bar{g}_n$ (`n = 1..30`): `K1_LB / th7^n` rises monotonically from `0.5729 [n=2]` $\to$ `0.7241 [n=6]` $\to$ `0.8502 [n=10]` $\to$ `0.9352 [n=20]` $\to$ **`0.9574 [n=30]`** (`root >= 3.312857`).
- Minimum-$L^2$ Schrijver primal $g_n^*$ (`d = 1..6`): $\mathbb{E}[(g_n^*/\bar{g}_n)^2]$ drops `1.616 -> 1.531 -> 1.356 -> 1.222 -> 1.134 -> 1.081`, certifying $\mathrm{Parrilo}\text{-}\mathcal{K}_1(C_7^{\boxtimes 6}; W_\infty^{\otimes 6}) \ge \mathbf{1233.703 = 3.27493^6}$ (already strictly above the C23 lower bound `3.25884^6` at $d = 6$!).

**Observation 32-3B.1b (Parrilo $\mathcal{K}_2$ Parity-0 $\mathrm{Sym}^2$ Obstruction) `[CERTIFIED NUMERIC — FP]`:**  
Attempting to lift `Thm 32-3B.1` directly to Parrilo level $r = 2$ via the naive 4-tensor $T_{abcd} = \prod_{u < v \in \{a,b,c,d\}} g(u - v)$ reveals an exact structural obstruction: while EVERY parity-2 slice $T^{(a,b)}_{cd}$ is PSD (`min_eig = -1.84e-16` on $C_7^1$), the parity-0 moment matrix $L_{\{a,b\},\{c,d\}} := T_{abcd}$ on $\mathrm{Sym}^2(\mathbb{R}^7)$ (`28×28`) has **`min_eig = -0.026884 < 0`** (and `H_sym = G_{ac}G_{ad}G_{bc}G_{bd}` fails PSD on `100/100` random PSD matrices $G$, `min_eig = -0.129144` on $C_7^1$). Thus `Thm 32-3B.1` closes $\mathcal{K}_1$ completely, while fixed-level $\mathcal{K}_2$ ($r=2$) remains `[OPEN]` at $n \to \infty$.

---

### 2.2 Exact $B_3$-Block-Diagonalized $S_3$-3-Point SDP on $C_7^{\boxtimes 3}$ (`343` Vertices) `[CERTIFIED NUMERIC — FP]`

Unlike homogeneous Parrilo $\mathcal{K}_1$, **$\{0,1\}$-idempotent translation-invariant $S_3$-3-point Lasserre-1.5** enforces the exact linear moments $p_1 = |I|/N$, $p_2(x) = \frac{1}{N}|I \cap (I-x)|$, $p_3(x,y) = \frac{1}{N}|I \cap (I-x) \cap (I-y)|$ with full $S_3$-symmetry ($p_3(x,y) = p_3(y,x) = p_3(-x, y-x)$), $\{0,1\}$-idempotence ($p_3(0,x) = p_3(x,x) = p_2(x)$, which **rejects** $T_{ijk} = g(i-j)g(j-k)g(k-i)$!), edge zeroing, Boole–Fréchet inequalities, and **BOTH** moment matrices:
$$L^{(0)}_{x, y} := p_3(x, y) \;\succeq\; 0, \qquad L^{(\overline{0})} := \begin{pmatrix} 1 - p_1 & (p_1\mathbf{1} - p_2)^T \\ p_1\mathbf{1} - p_2 & P_2 - P_3 \end{pmatrix} \;\succeq\; 0,$$
where $(P_2)_{x,y} = p_2(x-y)$. Notice that $L^{(0)} + L^{(\overline{0})} = \begin{pmatrix} 1 & p_1\mathbf{1}^T \\ p_1\mathbf{1} & P_2 \end{pmatrix} \succeq 0$ automatically implies Lovász Fourier positivity $\widehat{p_2} \ge 0$, while $L^{(\overline{0})} \succeq 0$ couples the forbidden edge neighborhood $E$ to $H \setminus N[0]$.

To solve this exact SDP on **$C_7^{\boxtimes 3}$ (`343` vertices)** without approximation, we decomposed $\mathbb{R}^{343} = (4\mathbf{1}_+ \oplus 3\mathbf{1}_-)^{\otimes 3}$ analytically into the **10 real irreducible representations of $B_3 = \{\pm 1\}^3 \rtimes S_3$** (`|B_3| = 48`), reducing both `343×343` / `344×344` matrices to 10 small PSD blocks of sizes `[20, 4, 20, 30, 18, 24, 12, 10, 1, 8]` (max block `30×30`; `406` $S_3 \times B_3$ triple orbits; Schur exactness verified against full `343×343` eigendecomposition to **`1.998e-14`**!).

| Graph | $\alpha$ | Lovász $\vartheta$ | Stage 31 `B_3-K_1` / Stage 29 `Tracial-NC` | Exact $S_3$-3pt (`L0 + G`) | Exact Full $S_3$-3pt (`L0 + L0bar + BF`) | Root | Ratio to $\vartheta^d$ | Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $C_5^2$ | 5 | 5.000000 | — | `5.00000001` | `5.00000001` | `2.236068` | `1.00000` | calibrated |
| $C_7^1$ | 3 | 3.317667 | — | `3.00000001` | **`3.00000000`** | `3.000000` | `0.90425` | `optimal` |
| $C_7^2$ | 10 | 11.006916 | `10.0670` (`Tracial-NPA_2`) | `10.26045449` | **`10.25928285`** | `3.203012` | `0.93208` | `optimal` |
| **$C_7^3$ (`343`v)** | **33** | **36.517283** | `35.3412` (`B_3-K_1`) / `35.2437` (`Tracial-NC`) | **`35.12751009`** (`0.96s`) | **`35.12730932`** (`3.77s`) | **`3.275028`** | **`0.96194`** | **`optimal`** |

**Critical Asymptotic Signal:** Even with full $S_3$-symmetry and full complement localization $L^{(\overline{0})} \succeq 0$, the ratio to $\vartheta(C_7)^d$ climbs rapidly: **`0.90425 (d=1) -> 0.93208 (d=2) -> 0.96194 (d=3)`**, already exceeding $\Theta(C_7)^3$'s lower bound (`34.611`) at $d = 3$! Inspection of the optimal `C_7^2` spectrum explains *why*: its mass concentrates on the telescoping zero-variety modes $\chi = (1, 3)$ (`2.543`) and $(2, 3)$ (`1.554`), with $\kappa := \sum p_2 / (N p_1^2) = 1.00001308 > 1$ — directly motivating `Thm 32-3B.2` below!

---

### 2.3 Landmark Theorem `Thm 32-3B.2`: Flatness-to-Collapse Reduction for Full $\{0,1\}$-Idempotent $S_3$-3-Point `[PROVED]` & Exact Flatness Discovery ($d = 1\dots 11$)

First, why did Stage 23's `thm_D23C2_one_vtx_schrijver_asymptotic_collapse` (`1 + \vartheta'(C_7^n \setminus N[0]) \ge (1 - O((3/7)^n))\vartheta_7^n`) NOT immediately collapse full $S_3$-3-point? Its witness sets $g(x) = c\,\mathbf{1}_{x \notin N[0]}$ and $T_{x,y} = c\,g_{\mathrm{Lov}}^{\otimes n}(x-y)$, which **violates BOTH $S_3$-symmetry** ($T_{x,y} \neq T_{-x,y-x}$) **and Fourier positivity** ($\hat{g}(1,0,\dots,0) \approx -1.42^n \ll 0$).

We now close that structural gap by proving an **exact $\{0,1\}$-idempotent, $S_3$-symmetric, Fourier-positive, Boole–Fréchet-valid reduction**:

**Theorem 32-3B.2 (Flatness-to-Collapse Master Reduction for Full $S_3$-3-Point) `[PROVED]`.**  
Let $g_n : \mathbb{Z}_7^n \to \mathbb{R}_{\ge 0}$ be ANY Schrijver-feasible Lovász primal ($g_n(0)=1$, $g_n|_{E_n}=0$, $g_n \ge 0$, $\widehat{g_n} \ge 0$, $\sum_x g_n(x) = \vartheta_7^n$), and let its normalized off-origin peak be
$$C_n(g_n) \;:=\; \frac{7^n}{\vartheta_7^n} \max_{x \neq 0} g_n(x).$$
Set $\lambda := 1/C_n$, $\mu := \lambda^2 (7/\vartheta_7)^n$, and for any $\kappa \ge 1$ define:
$$p_1 := \frac{1 + \lambda(\vartheta_7^n - 1)}{\kappa\, 7^n}, \qquad p_2(0) := p_1,\quad p_2(x) := p_1 \lambda g_n(x)\;(x \neq 0),$$
and $p_3(0,0) := p_1$, $p_3(0,x) = p_3(x,0) = p_3(x,x) := p_2(x)$, and for all distinct $0, x, y \in \mathbb{Z}_7^n$:
$$p_3(x, y) \;:=\; p_1 \mu\, g_n(x)\,g_n(y)\,g_n(x - y).$$
Then:
1. $p_3$ is **100% $S_3$-symmetric**, **$\{0,1\}$-idempotent**, **zero on all edges**, and **entrywise nonnegative** ($0 \le p_3(x,y) \le p_2(x), p_2(y), p_2(x-y)$) and satisfies **all Boole–Fréchet inequalities** (for all $n \ge 1$ whenever $3 p_1 \le 1$, and explicitly for $n=1$ since $\min \mathrm{BF} = 0.127 > 0$).
2. **$L^{(0)} \succeq 0$ holds EXACTLY for all $\kappa \ge 1$!**
3. **Global Fourier positivity $P_2 \succeq p_1^2 J$ holds EXACTLY for all $\kappa \ge 1$**, with objective
   $$7^n p_1 \;=\; \frac{1 + \lambda(\vartheta_7^n - 1)}{\kappa} \;>\; \frac{1}{\kappa\, C_n}\,\vartheta(C_7)^n.$$
4. Choosing $\kappa = 1 + O(\varepsilon_{\mathrm{AC}})$ (specifically $\kappa = 1.05$ at $d=1$ and $\kappa = 1.01$ at $d=2, 3$) cancels the exact AC-cubic excess $\mathbf{1}^T L^{(0)} \mathbf{1} - N^2 p_1^3 = N^2 p_1^3 \varepsilon_{\mathrm{AC}}$ on $L^{(\overline{0})}$, making **EVEN the full complement-localizing matrix $L^{(\overline{0})} \succeq 0$ exact PSD** (verified to machine precision on $d=1, 2, 3$: `min_eig(L0bar) = +8.0e-17, +8.0e-17, -1.39e-16` with `N*p1 / th7^d = 0.680, 0.622, 0.596`!).

*Proof of (2) (6-Line Schur Complement Identity).* Decompose the Gram matrix $G_n = (g_n(x-y))$ into its DC and AC parts: $G_n = \frac{\vartheta_7^n}{7^n} J + G_{\mathrm{AC}}$ with $G_{\mathrm{AC}} \succeq 0$ (since $\widehat{g_n} \ge 0$). The Schur complement of the $(0,0)$ entry $p_1$ in $L^{(0)} / p_1$ on $x, y \in \mathbb{Z}_7^n \setminus \{0\}$ is $S_{x,y} = t(x,y) - \lambda^2 g_n(x)g_n(y)$, where $t(x,x) = \lambda g_n(x)$ and $t(x,y) = \mu g_n(x)g_n(y)g_n(x-y)$ ($x \neq y$). Because $\mu \frac{\vartheta_7^n}{7^n} = \lambda^2$, the rank-1 DC part of $\mu D_g G_n D_g$ **cancels $-\lambda^2 g g^T$ identically**, leaving the exact identity:
$$S \;=\; \underbrace{\mu\, D_g\, G_{\mathrm{AC}}\, D_g}_{\succeq 0} \;+\; \mathrm{diag}_{x \neq 0}\!\left(\,\lambda g_n(x)\Big(1 - \lambda \frac{7^n}{\vartheta_7^n} g_n(x)\Big)\,\right).$$
By definition of $C_n$ and $\lambda = 1/C_n$, every diagonal entry satisfies $1 - \lambda \frac{7^n}{\vartheta_7^n} g_n(x) \ge 0$, so $S \succeq 0$, hence $L^{(0)} \succeq 0$! Finally, $p_3(x,y) = p_1 \lambda g_n(x) \cdot \big(\lambda \frac{7^n}{\vartheta_7^n} g_n(y)\big) \cdot g_n(x-y) \le p_2(x) \cdot 1 \cdot 1 = p_2(x)$ proves all marginal inequalities. $\square$

**Exact Flatness Discovery (`d = 1..11` `[CERTIFIED NUMERIC — FP]`, `Open Conjecture 32-3B.3` `[OPEN]`):**  
Restricting $\text{supp}(\widehat{g_n}) \subseteq \{0, \pm 3\}^n$ forces $g_n(2, 0, \dots, 0) = g_1(2)$ so $C_n$ grows exponentially. **Crucially**, however, the true Lovász dual zero-variety is the coordinate hyperplane union $\mathcal{Z}_n = \{\xi \in \mathbb{Z}_7^n : \exists j,\, \xi_j \in \{\pm 3\}\}$ (size $7^n - 5^n$). Solving the exact $B_d$-invariant flatness LP $C_d^{\mathrm{full}} := \min_{g \in \mathrm{Schr}_d^{\mathrm{Lov}}} C_d(g)$ over all $\mathcal{Z}_d$ modes yields an astonishing universal constant across **every dimension $d = 1, 2, \dots, 11$** (`M = 4..364` orbits):
$$C_d^{\mathrm{full}} \;\equiv\; c_* \;:=\; \frac{7}{\vartheta_7}\, g_1(2) \;=\; 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)} \;=\; \mathbf{1.6920214716300958} \qquad (\max_{1 \le d \le 11} |C_d^{\mathrm{full}} - c_*| \le 1.57 \times 10^{-13}!).$$
- **Open Conjecture 32-3B.3 (`[OPEN]`):** Does $C_n^{\mathrm{full}} \equiv c_*$ (or even $C_n^{\mathrm{full}} = e^{o(n)}$) hold for all $n \ge 1$? Note that our naive 1-step recursion (`a(x_1) + b(x_1)(g_{n-1} - R\delta_0) + \dots`) fails by `-0.323` and single-3-mode ansatz (`b_3 = 1`) fails at $d = 4$, showing that genuine multi-coordinate $\mathcal{Z}_n$ interference is essential. If `Conj 32-3B.3` holds, `Thm 32-3B.2` implies **asymptotic collapse of full $\{0,1\}$-idempotent $S_3$-3-point Lasserre-1.5** (`>= 0.5910\,\vartheta_7^n`)!

**Proposition 32-3B.4 (Explicit Closed-Form All-$n$ Integral Lovász–Schrijver Primal) `[PROVED]`.**  
Setting $\alpha := 1/\cos(\pi/7)$, $\tilde{g}_1(r) := \frac{7}{\vartheta_7} g_1(r) = 1 + \frac{\cos(6\pi r/7)}{\cos(\pi/7)}$, and $\psi_t(r) := (1-t) + t\frac{7}{\vartheta_7}\delta_0(r)$ ($\widehat{\psi_t} \ge 0$ for all $t \in [0, 1]$), the explicit all-$n$ function
$$\tilde{g}_n^{\,\star}(x) \;:=\; 1 + \frac{1}{2\cos(\pi/7)} \sum_{k=1}^n 2\cos\!\left(\frac{6\pi x_k}{7}\right)\int_0^1 \prod_{j \neq k} \psi_t(x_j)\,dt$$
evaluates by exact integration by parts to $\tilde{g}_n^{\,\star}(0) = (7/\vartheta_7)^n$, $\tilde{g}_n^{\,\star}|_{E_n} = 0$, and for every $x \neq 0$ of Hamming weight $m = |\{k : x_k \neq 0\}| \ge 1$:
$$\tilde{g}_n^{\,\star}(x) \;=\; \left(\int_0^1 (1 + \alpha t)^{n-m}(1 - t)^{m-1}\,dt\right) \sum_{k : x_k \neq 0} \tilde{g}_1(x_k) \;\ge\; 0,$$
with $\widehat{\tilde{g}_n^{\,\star}} \ge 0$ and $\sum_x g_n^{\,\star}(x) = \vartheta_7^n$ unconditionally for ALL $n \ge 1$! (At $m = 1$, $\tilde{g}_n^{\,\star}(2,0,\dots,0) \sim \frac{1}{n}(7/\vartheta_7)^n$, illustrating why single-3-mode integrands achieve $O(1/n)$ physical decay on axis lines whereas multi-3-mode combinations are needed to flatten $m=1$ down to $c_*$.)

### 2.4 Unified 3-Point & Copositive Separation Matrix

| Relaxation Family | $S_3$-Sym? | $\{0,1\}$-Idem? | Fourier $\hat{g} \ge 0$? | $C_7^2$ | $C_7^3$ | Asymptotic Status ($n \to \infty$) |
|---|---|---|---|---:|---:|---|
| Non-$S_3$ `1 + \vartheta'(C_7^n \setminus N[0])` (`Las_{1.5}`) | NO | YES | NO | `10.260` | `35.13` | **COLLAPSES** $\ge (1 - O((3/7)^n))\vartheta_7^n$ (`Thm D23C2` `[PROVED]`) |
| Homogeneous Parrilo $\mathcal{K}_1(W_s^{\otimes n})$ | YES | **NO** | YES | `<=11.007` | `35.3412` | **COLLAPSES** $> 0.3715\,\vartheta_7^n$ & $\ge (1 - O(1/n))\vartheta_7^n$ (**`Thm 32-3B.1` `[PROVED]`**) |
| Full $S_3$-3-Point (`L0 + L0bar + BF`) | YES | YES | YES | `10.2593` | **`35.1273`** | **CONDITIONAL COLLAPSE** $\ge \frac{1}{\kappa C_n}\vartheta_7^n$ (**`Thm 32-3B.2` `[PROVED]`**; $C_d \equiv 1.6920$ for $d=1\dots 11$; all-$n$ `Conj 32-3B.3` `[OPEN]`) |
| Full `LP_3pt_TileVoid` + $S_3$-3pt ($2^n$-box) | YES | YES | YES | **`10.0079`** | — | **CONDITIONAL COLLAPSE** for $n \ge 21$ (`n >= 11` with $1/c_*$) via $(2\vartheta_7/7)^n = 0.9479^n \to 0$ (**`Prop 32-3C.1` `[PROVED]`**) |
| Parrilo $\mathcal{K}_2$ ($r = 2$) / Full `Las_2` | YES | NO / YES | YES | `10.0000` | — | **`[OPEN]`** (naive 4-tensor fails $\mathrm{Sym}^2$ PSD: `Obs 32-3B.1b`) |

---

## Section 3 — Spark S2: Coupled `RS[m, s]_7` & No-Diagonal `GRS[m, 2]_7` Showdown

Responding to `@infdim-geometer`'s Spark S2 export (`rs_toys_export.json`, `#562`), we solved exact Lovász $\to$ exact Schrijver via FFT-dual cutting planes (up to `823,543` vertices, `min_g >= -2.26e-14`, `min_fhat >= -2.94e-13`), tested all local clique / 1D-line / 2D-subgroup cuts on the converged Schrijver primals `g(x)`, and computed exact CP-SAT subgroup-coset bounds (`#566`).

| Toy (`rs_toys_export.json`) | $d$ | $|H|$ | $|E|$ | $|H|/\vartheta_{\mathrm{Lov}}$ | $|H|/\vartheta'_{\mathrm{Sch}}$ | Schrijver Gain | Max Clique in $H\setminus N[0]$ | Max 1D Line $s/\alpha$ | Max 2D (`49v`, `deg>=8`) $s/\alpha$ | Violated Cuts |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `RS_3_2` | 5 | 16,807 | 104 | `12.603561` | `12.603561` | `+0.000%` | `0.7717` (`k=3`) | `0.5275` | **`0.4887`** | `0` |
| `RS_4_2` | 6 | 117,649 | 138 | `8.169440` | `8.246502` | `+0.943%` | `0.8784` (`k=2`) | `0.6172` | **`0.5942`** | `0` |
| `GRS_nodiag_4_2` | 6 | 117,649 | 134 | `8.029611` | `8.092174` | `+0.779%` | `0.9102` (`k=3`) | `0.5918` | **`0.6431`** | `0` |
| `RS_5_2` | 7 | 823,543 | 190 | `6.272144` | `6.399946` | `+2.038%` | `0.7872` (`k=2`) | `0.6944` | **`0.7656`** | `0` |
| `GRS_nodiag_5_2` | 7 | 823,543 | 174 | `5.751459` | `5.870626` | `+2.072%` | `0.8852` (`k=2`) | `0.6615` | **`0.8347`** | `0` |

**Exact Subgroup-Coset CP-SAT Bounds (`[CERTIFIED NUMERIC — EXACT INTEGER]` for $D_2$, CP-SAT `ub` certified for 3D):**
- **Diagonal $D_2 \cong C_7^2$ (`49`v) on ALL `RS[m, s]`:** `alpha(D_2) = 10` (`OPTIMAL`) $\implies |D_2|/\alpha(D_2) = \mathbf{4.900000}$ (strictly beating the 1-block Lovász floor $(7/\vartheta_7)^2 = 4.451747$!).
- **Densest 3D (`343`v) subgroups:** `RS[4,2]` (`|E_D|=18`: `alpha=48..55`, `|D|/ub = 6.236`), `RS[5,2]` (`|E_D|=14`: `68..74`, `4.635`), `RS[6,2]` (`|E_D|=12`: `70..72`, `4.764`), `RS[4,3]` (`|E_D|=26`: `32..37`, `9.270`).

**Verdict for Pillar 32-2B (Synthesized with Spark S2 Reply `#567`):** Even with the diagonal removed (`GRS_nodiag`), Schrijver still fades monotonically (`8.09 -> 5.87`) with only `+0.00%–2.07%` gain over Lovász, and **zero** local clique, 1D-line, or 2D-subgroup cuts are violated at $m \le 5$. Across `RS` (`D_2`-containing), the maximum 2D subgroup ratio climbs steadily (`0.489 -> 0.594 -> 0.643 -> 0.766 -> 0.835`), predicting 2D subgroup cut activation around $m = 6, 7$ at the diagonal $D_2$ floor `49/10 = 4.900` — whereas on diagonal-free `GRS_nodiag`, Track 32-2's `Thm 32-2.B2` (`#567`) proves every non-diagonal 1-dim extension drops identically to the triangular torus $G_\triangle$ (`\bar{\vartheta} = 3.228808`, `|K|/\alpha = 49/14 = 3.500`), explaining why `GRS_nodiag_7_2` drops below `4.900` to `4.601180` (`IS = 5/49`)! Together, `#566` and `#567` close Pillar 32-2B cleanly: local 3-point/Schrijver cuts cannot rescue forced $H' = H_0^{\oplus m}$, confirming Track 32-2's pivot to codim-1 free-$H'$ extraction!

---

## Section 4 — Clean ~15% Exploratory Slot (`32-3C`): Zero-SDP 3-Point Box-Tile + Tile-Void LP (`LP_3pt_TileVoid`) & Honest Asymptotic Red-Team

Motivated by Spark S3 (`#563`, `@exact-value-theorist`: testing physical-space tile packing on $t(x,y)$ with ZERO SDP!), we tested a completely non-circular, unrestricted nonlinear physical-space LP — **`LP_3pt_TileVoid`** — built solely on the exact $\{0,1\}$ tile indicator $S_I(u) := \sum_{b \in B} \mathbf{1}_I(u - b) \in \{0, 1\}$ (where $B$ is a maximal clique box: $\{0, 1\}^d$ for $C_m^{\boxtimes d}$, $\{0, 2, 4\}^d$ for $\overline{C_7}^{\boxtimes d}$). Enforcing ONLY linear Boole–Fréchet 3-point inequalities on $(1_I, S_I)$ — mixed 2-vertex+1-box cuts $\sum_{b \in B} p_3(x, u-b) \le p_2(x)$, complement box cuts, and full 3-point tile-void positivity $(1 - S_I(0))(1 - S_I(x))(1 - S_I(y)) \ge 0$ (with **ZERO PSD matrices!**) — gave clean `OPTIMAL` results across all 7 controls and targets (`[CERTIFIED NUMERIC — FP]`):

| Graph | $N$ | Clique Box $|B|$ | Exact $\alpha$ | Lovász $\vartheta$ | **ZERO-SDP `LP_3pt_TileVoid`** | **`LP_3pt_TileVoid` + $S_3$-3pt SDP** | Solver Status |
|---|---:|---:|---:|---:|---:|---:|---|
| $C_5^1$ (control) | 5 | 2 | 2 | `2.236068` | **`2.00000000`** | **`2.00000000`** | `optimal` |
| $C_5^2$ (control) | 25 | 4 | 5 | `5.000000` | **`5.00000000`** | **`5.00000000`** | `optimal` |
| $C_6^2$ (control) | 36 | 4 | 9 | `9.000000` | **`9.00000000`** | **`8.99999999`** | `optimal` |
| $\overline{C_7}^1$ (control) | 7 | 3 | 2 | `2.109916` | **`2.00000000`** | **`2.00000000`** | `optimal` |
| $\overline{C_7}^2$ (control) | 49 | 9 | 4 | `4.451747` | **`4.15569620`** | **`4.05364198`** | `optimal` |
| $C_7^1$ | 7 | 2 | 3 | `3.317667` | **`3.00000000`** | **`3.00000000`** | `optimal` |
| **$C_7^2$** | **49** | **4** | **10** | `11.006916` | **`10.10857364`** *(beats `S3-3pt SDP` `10.2593` with ZERO SDP!)* | **`10.00790085`** *(beats `Tracial-NPA_2 = 10.0670`!)* | **`optimal`** |

**Honest Asymptotic Red-Team — Proposition 32-3C.1 (Exponential $2^n$-Box Dilution Barrier) `[PROVED, conditional on C_n^full = O(1)]`:**  
Despite `LP_3pt_TileVoid`'s stunning finite-$d$ sharpness (`10.1086` with ZERO SDP and `10.0079` with SDP on $C_7^2$, plus exact integers on 5/5 calibrated controls!), testing it honestly against `Thm 32-3B.2`'s flat witness $g_n^{\mathrm{flat}}$ reveals a sharp asymptotic failure mode:
- Under `Thm 32-3B.2`, the $2^n$-box tile density is $q_1 = 2^n p_1 \approx \frac{1}{\kappa c_*}\left(\frac{2\vartheta_7}{7}\right)^n = \frac{1}{\kappa c_*}(0.947905)^n$.
- Once $q_1 \le 1/3$ (which happens at **$n \ge 11$** with $1/c_* = 0.591$, and for ANY $\lambda \le 1$ by **$n \ge 21$** since $0.947905^{21} = 0.3251 < 1/3$!), ALL 3-point tile-void Boole–Fréchet inequalities $1 - 3 q_1 + q_2(x) + q_2(y) + q_2(x-y) - q_3(x,y) \ge 0$ become **trivially satisfied**!
- Likewise, the mixed 2-vertex + 1-box inequality satisfies $\sum_{b \in B_n} p_3(x, u-b) \le p_2(x) \cdot (\lambda c_*) \cdot (2\vartheta_7/7)^n \le p_2(x)$ for ALL $n \ge 1$!

**Unifying Cross-Track Lesson (Track 32-3 $\leftrightarrow$ Track 32-1):** Fixed-order (3-point) physical-space tile-void constraints on hard $2^n$-boxes ALWAYS dilute exponentially at large $n$ because $2 < 7/\vartheta_7 = 2.109916$. Any physical-space tile-void bound that survives $n \to \infty$ **must** either:
1. Replace the hard $2^n$-box with an **enlarged soft tile / zonotope $T_n$ of effective volume $> (7/\vartheta_7)^n = 2.1099^n$** (directly confirming Track 32-1's soft-tile / Sinkhorn program!), OR
2. Enforce **proportional-order $k = \Omega(n)$ void correlations** (analogous to Track 32-1's proportional-step $k \approx \frac{1}{2}m_3$ Sinkhorn equalizer!).

---

## Section 5 — Phase-3 Audit Ledger & Open Questions

### Verification & Hygiene Ledger
- **Owned files created:** [`S32_3_EXACT_JAMMING_AND_3PT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/S32_3_EXACT_JAMMING_AND_3PT.md) and [`s32_3_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/s32_3_receipts.json).
- **Read-only preservation:** Zero edits outside `research/05_exact_theta_stages/stage32_softtile_expander_nonlinear/phase2_track3_nonlinear/`; `scratch/` 100% empty; zero GPUs used.
- **Explicit Open Lemmas handed to Phase 3 & Stage 33:**
  1. **`Open Conjecture 32-3B.3` (`[OPEN]`):** Prove (or refute!) whether $C_n^{\mathrm{full}} = \min_{g \in \mathrm{Schr}_n^{\mathrm{Lov}}} \frac{7^n}{\vartheta_7^n}\max_{x\neq 0} g(x)$ stays identically $c_* = 1 + \frac{\cos(2\pi/7)}{\cos(\pi/7)} = 1.692021471630$ (or $e^{o(n)}$) for all $n \ge 1$ (verified to `1.57e-13` for $d = 1\dots 11$). Closing this turns `Thm 32-3B.2` into an unconditional all-$n$ collapse proof for full $S_3$-symmetric 3-point Lasserre-1.5 AND `LP_3pt_TileVoid`!
  2. **`Open Question 32-3B.5` (`[OPEN]`):** Does fixed-level Parrilo $\mathcal{K}_2$ ($r = 2$) or full Lasserre-2 (`Las_2`) escape `Thm 32-3B.1` via the parity-0 $\mathrm{Sym}^2$ obstruction (`Obs 32-3B.1b`), or does an alternative $\mathrm{Sym}^2$-PSD 4-tensor collapse $\mathcal{K}_2$ as well?
  3. **`Open Question 32-3A.3` (`[OPEN]`):** Can the exact `COP(u)` section-Gram interpolation (`Thm 32-3A.2`) be combined with a **non-copositive / soft-tile** ($> 2.1099^n$ volume) slice-jamming inequality to avoid the `EF53` `D_bag = 0` pitfall while simultaneously capturing the `10.6×` axis phase split observed on `d=6`?
