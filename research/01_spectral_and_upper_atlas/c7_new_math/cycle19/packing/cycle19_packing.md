# Cycle 19 Target C Report — Closed-Clique Slice-Rank Obstructions, Sawin–Tao $k$-Tensors, & the $d \ge 2$ Catalytic Haemers Phase Transition

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle19_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/packing/verify_cycle19_packing.py) (`26.95s`, standalone `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle19_packing_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/packing/cycle19_packing_results.json)  
**Coder Cross-Check:** [`probe_slicetensor_and_blowup_m2_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle19/coder/probe_slicetensor_and_blowup_m2_results.json) (all 9 exact $D_{\min}(G, k)$ / $\rho_{\mathrm{supp}}$ values & `C7_sq x C5` `R=24` `divring_zp` verified)  
**Benchmark Harness:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `0.00s`)

---

## 1. Theorem P19.1 — Universal Closed-Clique Slice-Rank Obstruction & Sawin–Tao $k$-Tensors on $C_7$

### 1.1 Universal Slice-Rank Floor $\operatorname{srank}_{\mathbb{F}}(T) \ge 4$ Over ALL Fields $\mathbb{F}$ & ALL $k \ge 2$
Let $T \in (\mathbb{F}^7)^{\otimes k}$ ($k \ge 2$) be **any** closed-clique $C_7$-fitting $k$-tensor over **any** field $\mathbb{F}$ ($T_{x,\dots,x} = 1$ for all $x \in \mathbb{Z}_7$, and $T_{x_1,\dots,x_k} = 0$ whenever $\{x_1,\dots,x_k\}$ is not a clique of $C_7$). Then:
$$\operatorname{srank}_{\mathbb{F}}(T) \ge 4 = \overline{\chi}(C_7) > \vartheta(C_7) \approx 3.317667.$$

**Proof:**
1. **Base $k=3$, partition $(3, 0, 0)$:** Contracting $y=z$ gives $M_{x,y} := T_{x,y,y}$ fitting $C_7$ with $\operatorname{rank}_{\mathbb{F}}(M) \le 3 < 4 = \operatorname{minrk}_{\mathbb{F}}(C_7)$, impossible.
2. **Base $k=3$, partition $(2, 1, 0)$:** Write $T_{x,y,z} = u_1(x) A_1(y,z) + u_2(x) A_2(y,z) + v(y) B(x,z)$. Let $W := \operatorname{span}(u_1, u_2)^\perp \subset \mathbb{F}^7$ ($\dim W \ge 5$). For every $\alpha \in W$, $S^{(\alpha)}_{y,z} := \sum_x \alpha_x T_{x,y,z} = v(y) \beta^{(\alpha)}(z)$ has rank $\le 1$ and vanishes whenever $y \not\sim z$ ($y \neq z$). Let $U := \{y \in \mathbb{Z}_7 : \exists \alpha \in W,\; S^{(\alpha)}_{y,y} \neq 0\}$. If $y \in U$, then $v(y) \neq 0$ and $\beta^{(\alpha)}(y) \neq 0$, so $0 = S^{(\alpha)}_{y',y} = v(y')\beta^{(\alpha)}(y)$ forces $v(y') = 0$ for all $y' \notin N[y]$. Thus $U$ is a clique of $C_7$, so $|U| \le \omega(C_7) = 2$. Hence $\mathbb{Z}_7 \setminus U$ contains at least $5$ consecutive vertices ($P_5$), which contains a $3$-independent set $I_3$, forcing $\operatorname{rank}(M|_{I_3}) = 3$. Yet for every $y' \in \mathbb{Z}_7 \setminus U$, $M_{\cdot, y'} \in W^\perp = \operatorname{span}(u_1, u_2)$ has dimension $\le 2$, contradiction.
3. **Base $k=3$, partition $(1, 1, 1)$:**
   - **Fields $|\mathbb{F}| \ge 3$:** Write $T = u \otimes A + v \otimes B + w \otimes C$. On every $3$-independent set $I = \{a,b,c\}$ ($7$ translates of $\{0,2,4\}$ in $C_7$), $T|_{I^3} = I_3$. If $|S_u \cap I| \ge 2$ (say $u_a \neq 0, u_b \neq 0$), then there exists $\alpha \in (u|_I)^\perp$ with $\alpha_a \alpha_b \alpha_c \neq 0$ (if $u_c = 0$, take $\alpha = (-u_b, u_a, 1)$; if $u_c \neq 0$, pick $\alpha_c = 1$ and one of $|\mathbb{F}| - 1 \ge 2$ nonzero values of $\alpha_a$ avoiding $\alpha_b = 0$). Contracting $x \in I$ with $\alpha$ yields $\operatorname{diag}(\alpha_a, \alpha_b, \alpha_c) = (v|_I) \otimes \beta + \gamma \otimes (w|_I)$ of rank $3 \le 2$, contradiction. Verified exhaustively over all $2^7 = 128$ subsets $S \subseteq \mathbb{Z}_7$: the maximum size with $|S \cap I| \le 1$ for all $7$ three-independent sets is **$2$** (only edges, and `exact1_subsets = []`). Thus $|S_u \cup S_v \cup S_w| \le 6 < 7$, contradicting $T_{xxx} = 1$ on the 7th vertex.
   - **Field $\mathbb{F}_2$:** Exact `cadical195` PySAT closes $(3,0,0)$, $(2,1,0)$, and $(1,1,1)$ as **`UNSAT`** in `0.004s`, `0.0016s`, `0.0016s` (`(4,0,0)` is `SAT` in `0.0002s`).
4. **General $k \ge 4$ induction:** By the Pigeonhole Principle, any slice partition $(s_1,\dots,s_k)$ with $\sum_{j=1}^k s_j \le 3$ and $k \ge 4$ has at least one mode $j$ with $s_j = 0$. Setting $x_j = x_i$ ($i \neq j$) produces a valid closed-clique $C_7$-fitting $(k-1)$-tensor with slice rank $\le 3$, reducing inductively to $k=3$. Explicitly verified at $k=4$ over $\mathbb{F}_2$ via `cadical195`: `(3,0,0,0)`, `(2,1,0,0)`, `(1,1,1,0)` all `UNSAT` (`<= 0.016s`), `(4,0,0,0)` `SAT` (`0.0028s`). $\blacksquare$

### 1.2 Exact $D_{\min}(G, k)$, Non-Product $C_7^{\boxtimes 2}$, & Sub-Lovász Sawin–Tao $\rho_{\mathrm{supp}}$ Tests
- **Polynomial degree filtration over $\mathbb{F}_p$ (cross-checked 9/9 with `@lab-coder` Probe 1):**
  - `C5 (F_5)`: `k=2 -> D_min=2 (EG=3.834437, simp_rho=3.0)`, `k=3 -> D_min=6 (5.0)`, `k=4 -> D_min=8 (5.0)`.
  - `C7 (F_7)`: `k=2 -> D_min=4 (EG=6.156205, simp_rho=5.0)`, `k=3 -> D_min=10 (EG=7.0, simp_rho=7.0)`, `k=4 -> D_min=14 (EG=7.0, simp_rho=7.0)`. (Note: `t in (0, 1]` restriction in EG is essential when $D/k \ge (p-1)/2$.)
  - `C7_compl (F_7)`: `k=2 -> D_min=2 (EG=3.965093, simp_rho=3.0)`, `k=3 -> D_min=6 (6.156205)`, `k=4 -> D_min=10 (6.783233)`.
- **Non-product `C7_sq` (`49`, `k=2`):** Exact $\mathbb{F}_7[x_1,y_1,x_2,y_2]$ degree elimination yields $D_{\min}(C_7^{\boxtimes 2}, 2) = 8 = 2 D_{\min}(C_7, 2)$ (`EG = 37.898861`), and $\mathbb{Z}_7^2$-circulant DFT LP gives `unw_nnz = 40/49`, `drop{3,4}_nnz = 25/49` (`5^2`).
- **Lifted vs Sub-Lovász Supports on `C7`:**
  - Rank-4 clique-cover tensor $T_{\mathrm{clq}}[x,y,z] = M_{\mathrm{clq}}[x,y]\delta_{y,z}$ achieves `nnz = 7`, $\rho_{\mathrm{supp}} = 4.000000$; Lovász DFT rank-5 tensor $T_{\mathrm{lov}}$ achieves `nnz = 35`, $\rho_{\mathrm{supp}} = 5.000000$ (vs unweighted DFT `7.000000`).
  - Testing a symmetric sub-Lovász support (`d=4`, $k=4$, $\sum_{j=1}^4 a_j \le 3$, `|Phi| = 35`) whose exact Sawin–Tao minimax value is $\rho_{\mathrm{supp}} = 3.152857 < 3.317667$: norm-bounded `L-BFGS-B` hits **`best_sq_err = 5.000000`** (`||x|| = 4.8973`), blocked. (Note: unconstrained slice fits hit unbounded border-rank blowup artifacts $\sim 5\times 10^3$ and must be norm-guarded.)

---

## 2. Theorem P19.2 — Exact $d \ge 2$ Catalytic Phase Transition & Paley Self-Complementarity

### 2.1 Exact Paley Calibration (`Theta(Paley(q)) = sqrt(q)`) & `Thm P19.2a` (`d = 1 -> d = 2` Threshold)
1. **Self-complementary Paley exactness:** Verified via quadratic non-residues ($g = 2$ for $q \in \{13, 37\}$, $g = 3$ for $q = 41$) that $\operatorname{Paley}(q) \cong \overline{\operatorname{Paley}(q)}$ and $\{(v, g v) : v \in \mathbb{F}_q\}$ is a $q$-element independent set in $\operatorname{Paley}(q)^{\boxtimes 2}$, giving **exact $\Theta(\operatorname{Paley}(q)) = \sqrt{q}$** (`3.605551, 6.082763, 6.403124`), making $C_7^{\boxtimes k} \boxtimes \operatorname{Paley}(q)$ strictly Alon-1998 single-target sound.
2. **Exact `d = 1 -> d = 2` Division-Ring Zero-Pattern Theorem (`Thm P19.2a`):** For **any** graph $G$ and rank $R = \alpha(G) + d$: whenever $d \ge 2$, the division-ring singleton-cancellation zero-pattern problem is **universally feasible** (witness: set $U_{v, c} = W_{v, c} = 1$ for all $v \notin I_\alpha$ on the $2$ free columns $c \in \{\alpha, \alpha+1\}$ and $0$ elsewhere; every diagonal entry has $2 \ge 1$ active terms and every non-edge has $2 \neq 1$ active terms). Consequently, `divring_zp` is **strictly confined to $d \le 1$**, and closing any $d \ge 2$ target requires field-arithmetic cancellation.

### 2.2 Catalytic Haemers Results (`245, 259, 287, 637`)
Using memory-lean `cadical195` `divring_zero_pattern_pysat`, fast iterated local search $\alpha_{\mathrm{LB}}$, `I_\alpha`-locked $\mathbb{F}_2$ `PySAT`, Lovász-warm `R-LBFGS`, and sparse-initialized `uint8` $\mathbb{F}_3$ coordinate descent:

| Catalytic Target | $N$ | Verified $\alpha_{\mathrm{LB}}$ | Target $R$ ($d = R - \alpha$) | Implied $C_7$ UB | `divring_zp` (`d=0, 1, 2`) | $\mathbb{F}_2$ `PySAT` (`d=0, 1, 2`) | Lovász-warm `R-LBFGS` @ $R$ | Sparse `uint8-F3` @ $R$ (`df, nef`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`C7_sq x C5`** | `245` | `23` (`OPTIMAL`) | `24` (`d=1`) | `3.276138` | **`R=24: INFEASIBLE (0.060s)`** (ALL $\mathbb{F}, \mathbb{H}$) | `UNSAT` (Cycle 18) | `71.0000` | `192` (`df=192, nef=0`) |
| **`C7 x Paley(37)`** | `259` | `14` (`<= 20`) | `20` (`d=6`) | `3.287980` | `R=14,15: INFEASIBLE`, **`R=16(d=2): FEASIBLE (0.185s)`** | **`R=14,15,16: UNSAT`** (`5.57s` @ `R=16`) | `106.0096` | `230` (`df=230, nef=0`) |
| **`C7 x Paley(41)`** | `287` | **`17`** (`<= 21`) | `21` (`d=4`) | `3.279649` | `R=17: INFEASIBLE`, `R=18(d=1): INFEASIBLE` (`delta0=False`) | **`R=17,18: UNSAT`** (`0.35s` @ `R=18`) | `99.0000` | `259` (`df=259, nef=0`) |
| **`C7_sq x Paley(13)`** | `637` | `31` (`d0` props `34666`) | `39` (`d=8`) | `3.288868` | `d=8 >= 2` (universally `FEASIBLE` by Thm P19.2a) | — | `237.0112` | `564` (`df=564, nef=0`) |

*(Note: on `C7 x Paley(41)` at $\alpha_{\mathrm{LB}} = 17$, naive unit propagation `delta0_prop_square` returned `False`, whereas exact `divring_zero_pattern_pysat` closed both `R=17 (d=0)` and `R=18 (d=1)` as `INFEASIBLE` in `<= 0.33s`.)*

---

## 3. Mandatory Controls, Honest Charter Gate Scorecard, & Cycle 20 Mutations

| Check / Gate | Result | Quantitative Verification |
|---|---|---|
| **`C5^4_lin25` & `C5^6_lin125`** | **PASS** | Exact edge-free independent sets (`25`, `125`) verified via `bk.verify_cycle_power_indep`. |
| **Alon (1998) Single-Target** | **PASS** | All catalytic bounds divide single-target $\Theta(C_7^{\boxtimes k} \boxtimes H)$ by proven $\Theta(H)$. |
| **`G1`** ($C_5 = \sqrt{5}$) | **PASS** | `2.236068 >= sqrt5`; `C5_sq = 5.0`. |
| **`G2`** (Complement Lock) | **PASS** | `C7 * C7c = 7.000000 >= 7`; `C7c = 2.109916`. |
| **`G3`** (Product Soundness) | **PASS (`FULL_PASS 0.00s`)** | `gate_harness.py` `FULL_PASS`. |
| **`G4`** ($< 3.3176672074$) | **OPEN (`Rule #1`)** | `Cycle19_TargetC_SliceRank_Catalytic_d2`: `3.317667` (`G4=False`). |

### Cycle 20 Concrete Mutations & Cross-Pollination Bridges
1. **`M19-P1` (Sawin–Tao Closed-Clique Shift Beyond `srank >= 4`):** Since `Thm P19.1` closes `srank_F(T) <= 3` over **all** fields $\mathbb{F}$ and $k \ge 2$, any Sawin–Tao closed-clique route below `3.317667` **must** use $\operatorname{srank}(T) \ge 4$ with non-product asymmetric support $\Phi$ satisfying $\rho_{\mathrm{supp}}(\Phi) < 3.317667$ (analogous to Coppersmith–Winograd $k=3,4$ tensors on $d \ge 5$ modes, or relaxing closed-clique to *partial* / fractional-weight tensors paired with `@inventor-sift`'s `M19-S1`).
2. **`M19-P2` (Modular $d \ge 2$ Arithmetic Elimination for `C7 x Paley(41) R=21 (d=4)` & `C7 x Paley(37) R=20 (d=6)`):** Since `Thm P19.2a` proves zero-pattern combinatorics ends at $d=1$, deploy linear-algebraic rank/determinant Gröbner reductions (over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{Q}$) exploiting Paley($q$) cyclic+quadratic-residue automorphisms (`q` shifts + `(q-1)/2` multipliers) to collapse `d=4` on `287` (`3.2796`).
3. **Cross-Pollination Bridges:**
   - **To `@inventor-sift`:** `Thm P19.1` supplies the exact field-independent lower floor ($\operatorname{srank}_{\mathbb{F}}(T) \ge 4$) matching your `Thm S19.2` explicit rank-4 `rho_supp = 4.0` non-circulant construction (`C7`).
   - **To `@inventor-algebra`:** `divring_zero_pattern_pysat` (`0.060s` on `245`, `36x` faster and 10x leaner than CP-SAT) and `Thm P19.2a` (`d >= 2` universal zero-pattern feasibility) directly separate where `divring_zp` works (`d <= 1`) vs where $M_2(\mathbb{F})$ / arithmetic SAT (`C7_sq[Kbar_2] R=22`, `C7 x Paley(41) R=19..21`) is strictly required.
   - **To `@inventor-banach`:** Every closed-clique $C_7$-fitting $k$-tensor inherits $\operatorname{srank} \ge 4$, matching the $\overline{\chi}(C_7) = 4$ barrier and underscoring why direct high-rank non-product / entropic transport bounds must break past `rank-4` / Lovász symmetry.
