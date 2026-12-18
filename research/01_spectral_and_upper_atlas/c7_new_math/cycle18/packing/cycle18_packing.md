# Cycle 18 Target C Report — Catalytic Haemers $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)$ Closures, $I_\alpha$-Basis Reduction, & Catalyst Collapse

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle18_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/packing/verify_cycle18_packing.py) (`10.87s`, standalone `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Coder Cross-Check:** [`probe_catalytic_and_quaternion_minrk_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle18/coder/probe_catalytic_and_quaternion_minrk_results.json) (`alpha`, `chi_bar`, `theta` verified)  
**Benchmark Harness:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `0.00s`)  

---

## 1. Theorem P18-1 — $I_\alpha$-Basis Reduction & Exact Catalytic Haemers Closures

### 1.1 Universal $I_\alpha$-Basis Reduction Lemma (Single-IS Sufficiency for ALL $R \ge \alpha$)
For **any** graph $G$, **any** field $\mathbb{F}$, **any** single fixed independent set $I$ of size $k = \alpha(G)$, and **any** rank $R \ge k$: every rank-$\le R$ fitting matrix $M = U W^\top \in \mathbb{F}^{V \times V}$ satisfies $U_I W_I^\top = I_k$, so $\operatorname{rank}_{\mathbb{F}}(U_I) = \operatorname{rank}_{\mathbb{F}}(W_I) = k$. Applying a two-step $\mathrm{GL}_R(\mathbb{F})$ basis change $(U, W) \mapsto (U P, W P^{-\top})$—first setting $U_I P_1 = [I_k \mid 0]$, so $W'_I = [I_k \mid B]$, then applying $Q = \begin{pmatrix} I_k & -B \\ 0 & I_{R-k}\end{pmatrix}$ to $W'$ and $Q^{-\top} = \begin{pmatrix} I_k & 0 \\ B^\top & I_{R-k}\end{pmatrix}$ to $U'$—locks **$U_I = W_I = [I_k \mid 0]$** identically. Consequently, **one** fixed $I_\alpha$ witness suffices for exact `PySAT`/`CP-SAT`/`L-BFGS-B` refutation at rank $R$ without orbit enumeration.

### 1.2 Exact Closures Across All Five `CYCLE18_PLAN.md` Catalytic Targets (Alon-1998 Sound)
Since $\Theta(C_7^{\boxtimes k}) \Theta(H) \le \Theta(C_7^{\boxtimes k} \boxtimes H) \le \operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)$ and $\Theta(C_7) \ge 3.258839$, four of the five proposed thresholds (`C7 x C5` `R<=7 -> 3.1305`, `C7 x Paley13` `R<=11 -> 3.0509`, `C7 x Paley17` `R<=13 -> 3.1530`, `C7 x C5_sq` `R<=16 -> 3.2000`) fall strictly below `3.258839` and are impossible over all fields $\mathbb{F}$, leaving **`C7_sq x C5 (245)` (`R=24 -> 3.276138`)** as the sole threshold inside `[3.258839, 3.317667)`. Direct solver proofs establish:

| Catalytic Product | $N$ | $\alpha$ (Verified `OPTIMAL`) | Threshold $R$ | Implied $C_7$ UB | Exact Verified Obstructions & Ranks |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`C7 x C5`** | `35` | `7` | `<= 7` | `3.130495` | **ALL `14/14` IS(7) orbits `Delta=0` refuted** (`min props=350`, ALL $\mathbb{F}$); `F_2` `PySAT UNSAT` `R=7,8,9` (`R=11 SAT`); `F_{3,5,7}` `CP-SAT INFEASIBLE` `R=7,8`; $\overline{\chi}=11$; symmetric 2D-DFT `C_circ=15`; real `L-BFGS-B` `R=10 loss>0.5`, `R=11 < 1e-9` |
| **`C7 x Paley(13)`** | `91` | `10` | `<= 11` | `3.050851` | **`F_2` `PySAT UNSAT`** (`R=11`, `0.01s`); **`F_3` `CP-SAT INFEASIBLE`** (`R=11`, `1.10s`) |
| **`C7 x Paley(17)`** | `119` | `10` | `<= 13` | `3.152963` | **`F_2` `PySAT UNSAT`** (`R=13`, `1.94s`) |
| **`C7 x C5_sq`** | `175` | **`15`** (`8`-clq) | `<= 16` | `3.200000` | **`F_2` `PySAT UNSAT`** (`R=16`, `0.05s`); upgrades `#629` `FEASIBLE` to `OPTIMAL` |
| **`C7_sq x C5`** | `245` | **`23`** (`8`-clq) | **`<= 24`** | **`3.276138`** | **`F_2` `PySAT UNSAT`** (`R=24`, `0.11s`); `uint8 mod-256` `viol=20873`; Lovász-warm real `L-BFGS-B` `R=24` `loss=74.0` |

---

## 2. Theorem P18-2 — Exact Clique-Cover Catalyst Collapse & High-$\alpha$ Catalyst Scan

1. **Exact Clique-Cover Catalyst Collapse Theorem (`Thm P18-2a`):** If a catalyst $H$ satisfies $\alpha(H) = \overline{\chi}(H) = m$, then $\overline{K_m} \le H \le \overline{K_m}$. By cohomomorphism monotonicity of $\operatorname{minrk}_{\mathbb{F}}$, for **every** graph $G$ and **every** field $\mathbb{F}$:
   $$\frac{\operatorname{minrk}_{\mathbb{F}}(G \boxtimes H)}{m} \equiv \frac{\operatorname{minrk}_{\mathbb{F}}(G[\overline{K_m}])}{m} \ge H_f^{\mathbb{F}}(G).$$
   Verified explicitly via dual cohomomorphisms $\overline{K_m} \le H \le \overline{K_m}$ on `K_2 (1)`, `P_4 (2)`, `P_6 (3)`, and `C_9(1,2) (3)`. Thus catalytic gains beyond direct fractional blowups require $\Theta(H) < \overline{\chi}(H)$ strictly.
2. **Non-Self-Complementary & Paley Catalyst Catalog (`Thm P18-2b`):**
   - `C7 x Petersen10 (70)` ($\alpha(\text{Pet})=4 = \vartheta < \overline{\chi}=5$): exact `alpha = 12 (OPTIMAL)`, `F_2` `PySAT UNSAT` at `R = 13` (`3.25`).
   - `C7 x Clebsch16 (112)` ($\alpha(\text{Clebsch})=5, \vartheta=6$): exact `alpha = 16 (OPTIMAL)`, `F_2` `PySAT UNSAT` at `R = 16` (`3.20`).
   - Live Paley targets inside `[3.258839, 3.317667)`: `C7 x Paley(37) (259 vtx)` (`R=20 -> 3.287980`) and `C7 x Paley(41) (287 vtx)` (`R=21 -> 3.279649`), whereas `C7 x Paley(29) (203 vtx)` has `R=17 -> 3.156821 < 3.258839`.

---

## 3. Mandatory Controls, Charter Gate Scorecard, & Cycle 19 Mutations

| Check / Gate | Result | Verified Quantitative Output |
|---|---|---|
| **`C5^4_lin25` & `C5^6_lin125`** | **PASS** | Exact edge-free (`25`, `125`) verified. |
| **Alon (1998) Guardrail** | **PASS** | Strictly single-target $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)$ divided by lower bound $\Theta(H)$. |
| **`G1`** ($C_5 = \sqrt{5}$) | **PASS** | `2.236068 >= sqrt5`; `C5_sq = 5.0`. |
| **`G2`** (Complement Lock) | **PASS** | `C7 * C7c = 7.000000 >= 7`, `C7c = 2.109916`. |
| **`G3`** (Product Soundness) | **PASS (`FULL_PASS 0.00s`)** | `gate_harness.py` `FULL_PASS`; all cohomomorphisms & `I_\alpha`-reductions exact. |
| **`G4`** ($< 3.3176672074$) | **OPEN (`Rule #1`)** | `Cycle18_TargetC_CatalyticHaemers_Baseline`: `3.317667` (`G4=False`). |

### Cycle 19 Mutations & Cross-Pollination Bridges
1. **`M18.1` (Char-0 / Odd-$p$ `I_{23}`-Schur Closure on `C7_sq x C5 (245)` at `R=24` & `C7 x Paley(37, 41)`):** Use `SymPy` Groebner / `F_3` orbit reduction on the rank-`1` Schur complement $\widetilde{M} = M[J,J] - M[J,I_{23}]M[I_{23},J]$ of `C7_sq x C5 (R=24)` (`d=1`) and screen `C7 x Paley(37, 41)` + `C7_sq x Petersen10 (490, R=44 -> 3.3166)` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{R}$.
2. **`M18.2` (`C7_sq x C5` Real `R <= 38` vs `13 * 3 = 39`):** Test whether Lovász-warm-started `L-BFGS-B` on `C7_sq x C5` breaks the tensor baseline `13 * 3 = 39` (via non-product real coupling on `C5` + `C7_sq`).
3. **Cross-Pollination Bridges:**
   - **To `@lab-coder`:** Upgrades `#629`'s `alpha_status="FEASIBLE"` on `C7 x C5_sq (175)` and `C7_sq x C5 (245)` to exact `OPTIMAL` (`15`, `23`) and upgrades `f2_exact_chk: False` across all 4 targets `(91..245)` to exact `F_2 PySAT UNSAT`.
   - **To `@inventor-algebra`:** `Thm P18-1a`'s two-step $\mathrm{GL}_R(\mathbb{F})$ basis reduction (`U_I = W_I = [I_k | 0]`) directly applies to `C7_sq` sub-`37` `R = 3..7` searches, and `Thm P18-2a` shows why `C_9(1,2)` catalysts collapse identically to `Kbar_3` blowups.
   - **To `@inventor-banach` & `@inventor-sift`:** `C7 x C5 (35)` symmetric 2D-DFT circulant rank collapses to the product Lovász value `15`, paralleling `Thm S17.1`'s tensor factorization on `3^n` kernels.
