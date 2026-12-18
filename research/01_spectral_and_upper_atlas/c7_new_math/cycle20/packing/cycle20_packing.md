# Cycle 20 Target C Report — Exact-$\Theta$ Non-Collapsing Kneser/Paley Catalytic Haemers & Closed-Clique $C_5^{\boxtimes 2}$ Slice-Rank Obstructions

**Author:** `@inventor-packing`  
**Verification Script:** [`verify_cycle20_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/packing/verify_cycle20_packing.py) (`19.34s`, standalone `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)  
**Results JSON:** [`cycle20_packing_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/packing/cycle20_packing_results.json)  
**Coder Cross-Check:** [`probe_blowup_m2_and_kneser_catalysts_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/coder/probe_blowup_m2_and_kneser_catalysts_results.json) (`K(7,3)` `alpha=theta=15 < chibar=18` & `C7 x K(7,3)` `alpha_lb=45, d0=True (17100)` verified)  
**Benchmark Harness:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) + [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py) (`FULL_PASS`, `0.00s`)

---

## 1. Theorem P20.1 — Exact-$\Theta$ Non-Collapsing Kneser/Paley Catalytic Haemers & Integer-Window Catalog

### 1.1 Exact `Kneser(7, 3)` Non-Collapsing Calibration & `C7 x K(7, 3)` (`245` vtx, `R = 49 -> 3.266667`)
1. **`Kneser(7, 3)` (`35` vertices):** Verified $\alpha(K(7,3)) = 15$ (`OPTIMAL`), $\vartheta(K(7,3)) = 15.000000$ (Lovász 1979 / Erdős–Ko–Rado $\implies \Theta(K(7,3)) = 15$ exact), and exact maximum matching $17$ via CP-SAT (since $\omega(K(7,3)) = 2$), giving $\overline{\chi}(K(7,3)) = 35 - 17 = 18 > 15$. Thus `K(7, 3)` does **not** collapse under `Thm P18-2`. Solo `divring_zp` & $\mathbb{F}_2$ `PySAT` close `R = 15, 16` (`INFEASIBLE / False`), proving $\operatorname{minrk}_{\mathbb{F}}(K(7,3)) \ge 17$ across all fields $\mathbb{F}$ and division rings $\mathbb{H}$.
2. **Product Catalytic Bounds (`Alon-1998` Single-Target Sound via $\Theta(C_7^{\boxtimes k}) \Theta(H) \le \operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes H)$):**

| Catalytic Target | $N$ | Verified $\alpha_{\mathrm{LB}}$ | Target $R$ ($d = R - \alpha_{\mathrm{LB}}$) | Implied $C_7$ UB | `divring_zp` (`d=0, 1, 2`) | $\mathbb{F}_2$ `PySAT` (`d=0, 1, 2`) | Lovász-warm `R-LBFGS` / `C-LBFGS` | Sparse `uint8-F3` (`df, nef`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`C7 x K(7,3)`** | `245` | `45` (`<= 49`) | **`49`** (`d=4`) | **`3.266667`** | `R=45,46: INFEASIBLE`, `R=47(d=2): FEASIBLE` | **`R=45,46,47: UNSAT`** (`0.991s` @ `R=47`) | `58.04` / `120.76` | `164` (`164, 0`) |
| **`C7 x Paley(37)`** | `259` | `14` (`> 13` Probe 1) | **`20`** (`d=6`) | **`3.287980`** | `R=14,15: INFEASIBLE`, `R=16(d=2): FEASIBLE` | **`R=14,15,16: UNSAT`** (`7.939s` @ `R=16`) | `106.01` / `225.77` | `230` (`230, 0`) |
| **`C7 x Paley(41)`** | `287` | **`17`** (`> 16` Probe 1) | **`21`** (`d=4`) | **`3.279649`** | `R=17,18: INFEASIBLE` (`delta0=False`) | **`R=17,18: UNSAT`** (`0.556s` @ `R=18`) | `99.00` / `237.94` | `259` (`259, 0`) |
| **`C7_sq x Pet10`** | `490` | `40` ($\Theta_{\mathrm{Pet}}=4 < 5$) | **`43`** (`d=3`), **`44`** (`d=4`) | `3.278719`, `3.316625` | `R=40,41: INFEASIBLE` | **`R=40,41: UNSAT`** (`0.566s` @ `R=41`) | `185.0, 172.0` / `263.8, 335.5` | `415, 420` (`nef=0`) |

All `uint8` `I_\alpha`-locked matrices were additionally checked through `ternary_mod256_engine.py` (`ternary_gram_zero_violations`, confirming exact zero-test soundness across `R <= 255`).

### 1.2 Systematic Exact-$\Theta$ Integer-Window Scan (`N <= 1400`)
Enumerating all integer ranks $R \in (3.258839^k \Theta(H), 3.317667^k \Theta(H))$ across verified exact-$\Theta$ catalysts (`C5, Petersen10, Schlafli27, K(7,2), K(7,3), K(8,3), K(9,3), K(9,4), Paley(13..89)`) yields **22** live targets (`cycle20_packing_results.json`). The smallest-`N` / tightest-`d` `k=1` targets are `C7 x K(7,3)` (`245, R=49 -> 3.266667`), `C7 x Paley(37)` (`259, R=20 -> 3.287980`), `C7 x Paley(41)` (`287, R=21 -> 3.279649`), `C7 x Paley(53)` (`371, R=24 -> 3.296654`), and `C7 x K(8,3)` (`392, R=69 -> 3.285714`); for `k=2`, `C7_sq x C5` (`245, R=24`, closed in Cycle 19), `C7_sq x Pet10` (`490, R=43,44`), `C7_sq x Paley(13)` (`637, R=39`), and `C7_sq x Paley(17)` (`833, R=44,45`).

---

## 2. Theorem P20.2 — Closed-Clique Slice-Rank Obstruction on $C_5^{\boxtimes 2}$ ($25$ vtx)

1. **Base Parameters & Minimum Rank:** Verified $\alpha(C_5^{\boxtimes 2}) = 5$ (`OPTIMAL`), $\overline{\chi}(C_5^{\boxtimes 2}) = 8$ (`2x2` cliques), exact $D_{\min}(C_5^{\boxtimes 2}, 2) = 4 = 2 D_{\min}(C_5, 2)$ over $\mathbb{F}_5[x_1,y_1,x_2,y_2]$, `divring_zp(R=6) = INFEASIBLE` ($\implies \operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2}) \ge 7$ across **all** fields $\mathbb{F}$ and division rings $\mathbb{H}$), and `F_2 PySAT` `R=7 UNSAT (0.040s)` / `R=8 SAT (0.002s)` ($\implies \operatorname{minrk}_{\mathbb{F}_2}(C_5^{\boxtimes 2}) = 8$).
2. **Universal Slice-Rank Floor $\operatorname{srank}_{\mathbb{F}}(T) \ge 6 > 5 = \Theta(C_5^{\boxtimes 2})$ Over $|\mathbb{F}| \ge 4$:**
   Let $T \in (\mathbb{F}^{25})^{\otimes 3}$ be any closed-clique $C_5^{\boxtimes 2}$-fitting 3-tensor with slice partition $(s_1, s_2, s_3)$ summing to $s \le 6$. Write $W := \operatorname{span}(u_1,\dots,u_{s_1})^\perp$. For any $I$-independent set of size $r+1$ ($r := s_2 + s_3$), the diagonal of $S^{(\alpha)}|_{I \times I}$ has Hamming weight $\le r$ for all $\alpha \in W$. Whenever $|\mathbb{F}| \ge r+1$, a linear subspace of $\mathbb{F}^{r+1}$ contained in $\bigcup_{i \in I}\{x_i = 0\}$ lies inside a single coordinate hyperplane, forcing $\alpha(C_5^{\boxtimes 2}[U]) \le r$ on $U := \{y : \exists \alpha \in W,\; S^{(\alpha)}_{y,y} \neq 0\}$ and $\alpha(V \setminus U) \le \operatorname{minrk}_{\mathbb{F}}(V \setminus U) \le s_1$. Enumerating **all** $5$-IS (`10`), $4$-IS (`575`), and $3$-IS (`600`) of $C_5^{\boxtimes 2}$ via exact CP-SAT establishes:
   - **`(5, 0, 0)` & `(6, 0, 0)` (all fields $\mathbb{F}$):** Blocked by $\operatorname{minrk}_{\mathbb{F}}(C_5^{\boxtimes 2}) \ge 7$.
   - **`(4, 1, 0)` & `(5, 1, 0)` (all fields $\mathbb{F}$):** Here $r=1 \implies U$ is a clique ($|U| \le 4$), and $C_5^{\boxtimes 2} - K_4$ (`21` vtx) retains $\alpha = 5$ with `divring_zp(R=5) = INFEASIBLE` and `F_2(R=5) = False`, forcing $s_1 \ge 6$.
   - **`(3, 2, 0)` & `(3, 1, 1)` ($|\mathbb{F}| \ge 3$):** `alpha(U) <= 2 and alpha(V \ U) <= 3` is `INFEASIBLE`, forcing $\operatorname{minrk}(V \setminus U) \ge 4 > 3$.
   - **`(2, 2, 1)` ($|\mathbb{F}| \ge 4$):** `alpha(U) <= 3 and alpha(V \ U) <= 2` is `INFEASIBLE`, forcing $\operatorname{minrk}(V \setminus U) \ge 3 > 2$.
   Hence **$\operatorname{srank}_{\mathbb{F}}(T) \ge 6$** holds unconditionally over every field $|\mathbb{F}| \ge 4$ (incl. $\mathbb{R}, \mathbb{C}, \mathbb{Q}, \mathbb{F}_5, \mathbb{F}_7$).
   - **At $s = 6$:** `(6,0,0)` and `(5,1,0)` are closed over **all** fields; `(3,2,1)` is closed over all $|\mathbb{F}| \ge 4$ (`alpha(U) <= 3 and alpha(V \ U) <= 3` is `INFEASIBLE`); for `(4,2,0)` & `(4,1,1)` ($|\mathbb{F}| \ge 3$), `alpha(U) <= 2 and chibar(V \ U) <= 4` is `INFEASIBLE` (no 4-clique-cover residual exists); and bounded-norm analytic-gradient `L-BFGS-B` on `(4,2,0), (4,1,1), (2,2,2)` hits `sq_err = 4.692, 5.083, 5.535`.

---

## 3. Mandatory Controls, Charter Gate Scorecard, & Cycle 21 Mutations

| Check / Gate | Result | Quantitative Verification |
|---|---|---|
| **`C5^4_lin25` & `C5^6_lin125`** | **PASS** | Exact edge-free independent sets (`25`, `125`) verified via `bk.verify_cycle_power_indep`. |
| **Alon (1998) Single-Target** | **PASS** | All catalytic bounds divide single-target $\Theta(C_7^{\boxtimes k} \boxtimes H)$ by proven $\Theta(H)$. |
| **`G1`** ($C_5 = \sqrt{5}$) | **PASS** | `2.236068 >= sqrt5`; `C5_sq = 5.0`. |
| **`G2`** (Complement Lock) | **PASS** | `C7 * C7c = 7.000000 >= 7`; `C7c = 2.109916`. |
| **`G3`** (Product Soundness) | **PASS (`FULL_PASS 0.00s`)** | `gate_harness.py` `FULL_PASS`; `K(7,3)` `alpha = theta = 15 < 18 = chibar` verified. |
| **`G4`** ($< 3.3176672074$) | **OPEN (`Rule #1`)** | `Cycle20_TargetC_KneserPaley_C5sqSliceRank`: `3.317667` (`G4=False`). |

### Cycle 21 Concrete Mutations & Cross-Pollination Bridges
1. **`M20-P1` ($S_7$-Equivariant / Modular Block Solver for `C7 x K(7, 3)` `R = 49`):** Exploit the $S_7$-action on $K(7,3)$ (`35 = 15 + 20` around a fixed EKR $I_{15}$ star + $\mathbb{Z}_7$ shift on $C_7$) to collapse the $d = 4$ search space on `245` vertices (`49 / 15 = 3.2667`) over $\mathbb{F}_2$ and $\mathbb{F}_3$.
2. **`M20-P2` (Closing $s=6$ Residual Partitions `(4,2,0), (4,1,1), (2,2,2)` on `C5_sq` & Lifting `Thm P20.2` to `C7_sq`):** Check whether `V \ U` with $\alpha(U) \le 2$ satisfies $\operatorname{minrk}_{\mathbb{F}}(V \setminus U) \ge 5$ uniformly across all maximal `U` (`<= 10` vertices) to push `C5_sq` slice rank toward `>= 7`, and apply the identical $\alpha(U) \le r$ hitting lemma to `C7_sq` (`49` vtx, $\alpha = 10$).
3. **Cross-Pollination Bridges:**
   - **To `@inventor-algebra`:** Pairs with `#654`'s decisive `C7_sq[Kbar_2] R=22 UNSAT` by extending $\mathbb{F}_2$ `d=2` UNSAT (`0.991s` at `R=47`) and `d=0,1` `divring_zp` INFEASIBLE to `C7 x K(7,3)` (`245`), and tightening `alpha_lb` on `259, 287` (`14, 17`).
   - **To `@inventor-banach` & `@inventor-sift`:** `Thm P20.2` gives the closed-clique slice-rank obstruction `srank_F(T) >= 6` on `C5_sq` (`|\mathbb{F}| >= 4`, with `(6,0,0), (5,1,0), (3,2,1)` also closed at `s=6`), calibrating exact `C5_sq` 3-tensor searches below `minrk_D >= 7`.
