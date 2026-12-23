# Move 5 — `S4` Non-Perron JSR & Switching-Matrix Analysis (`Sigma_7`, `Cycle24A`, `H ⊠ Hbar ⊠ C_7`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`25/25` independent checks); no rate beat `Cycle24A d=700`, but `G_{C5}` overturned `stage22`'s `3.0` saturation claim via non-Perron `L=2` switching (`3.162278 = sqrt(10) > 3.0`)** |
| Date | 2026-12-23 |
| Seam | **`S4`** (Blueprint Move 3b — non-Perron JSR escape beyond `NonPerronBarrier.lean`) |
| Question | Does non-Perron JSR switching over audited $(\Sigma_7, \sep)$ substitutions, `Cycle24A` `hetGao` cocycles, or $H \boxtimes \overline{H} \boxtimes C_7$ graph transfer matrices beat single-matrix Perron ceilings or the `d=700` record (`3.2588407547489267`)? |
| Closed assumptions broken | `NonPerronBarrier.lean` (single finite nonnegative integer Perron matrix) and `stage22/cycle1/wedge_d_c1.md` (`C_5, k=1` empirical `JSR = 3.000000` saturation claim). |
| Verifier | [`checks/verify_move5.py`](checks/verify_move5.py) — **`OVERALL: PASS | failed=[]`** (`25/25` zero-shared-code checks). |

## Headline Findings

1. **No rate beat `Cycle24A d=700` (`3.2588407547489267`).** All certified $(\Sigma_7, \sep)$ anchors hit tight weighted Lovász ceilings monotonically falling to **`3.25884409`** at `R170` (`d=170`, just `4.02e-6` above `C_2(R170) = 3.25884007`).
2. **Textbook non-Perron JSR switching jumps verified in ALL three families:**
   - **$\Gamma_2 = \overline{H_6} \boxtimes H_6 \boxtimes H_6$ (`216` verts, `181` harvested valid binary substitutions, `56` non-triangular `colB_offdiag`):** On `R5`, `max_single = 3.25786597` (`alpha(C_7^5)^{1/5}`), while the `L=2` switching pair `milp_R5_id_4 @ milp_R5_id_1` hits **`3.25802074 = C_2(R5)^{1/10}`**! On `R170`, `max_single = 3.25883199` vs `L=2 = 3.25884007 = C_2(R170)^{1/340}` (`lyap_ub = 3.26654117 < vartheta(C_7)`).
   - **$S_{3b}$ linearized (`12` matrices):** On `R5`, `single = 3.25808261 < prod12 (L=4) = 3.25809714` (`lp1_ub = 3.26168312`). On `R10A`, `single = 3.25821878 < prod12 = 3.25822696`. On `R170`, `single = prod12 = 3.25882312`, **`lp1_ub = 3.25884866`**. Nonlinear degree-3 `S_{3b}` greedy iteration saturates at **`3.25882690`** (below `C_2(R170)`).
   - **$H \boxtimes \overline{H} \boxtimes C_7$ (`k=1`) — `stage22`'s `C_5` `JSR = 3.0` claim REFUTED:** For $H = C_5$ (`175` verts, `105` `Aut`-closed matrices), every single matrix has $\rho(M_i) \le 3.000000$, yet **non-Perron `L=2` switching jumps strictly above `3.0`**: saved verified pair `uniform_aut @ rand_mat_2_aut` (`M_0 M_2`) gives **`3.073471`**, `rand_mat_2` with its $D_5$-conjugate `(3,4,0,1,2)` gives **`3.071020`** (`0` conflicts across all 45 composed pairs in $C_5 \boxtimes \overline{C_5} \boxtimes C_7^2$), and `Aut`-closed pair `[2, 23]` hits **`3.162278 = sqrt(10)`** (with certified harvested `lyap_ub = 3.268738`).
3. **`Cycle24A` (`d=700`) `hetGao` / `Vec_4` asymptotic ceiling:** Homogeneous eigenvalues of $T_{R_5}$ are $\{359, 322^{\times 6}\}$, so for any auxiliary code sequence with growth $\lambda_J > 359^{1/5} = 3.243547$, $\lim_{d\to\infty} Q_B^{(d)\,1/d} = \lambda_J$ (finite prefactor boost only; verified to `d=500`). In `Cycle24A`, `shared9` gives `J_9^{1/45} = 3.25858828`, `Q_9^{1/45} = 3.18635545`, avoiding fraction `q = 0.364681`.

## 1. Part 1 — Weighted Lovász Ceilings ($\vartheta_w(H_6)^{1/d} = \vartheta_w(H_7)^{1/d}$) & Switching Families

| Anchor | `d` | `B^{1/d}` | `C_2^{1/(2d)}` | `th_w(H_6)^{1/d}` | `th_w(H_7)^{1/d}` | SDP gap |
|---|---:|---:|---:|---:|---:|---:|
| `R5` | 5 | `3.24353725` | `3.25802074` | `3.25931652` | `3.25931652` | `2.11e-12` |
| `R10A` | 10 | `3.24534473` | `3.25825279` | `3.25924183` | `3.25924183` | `2.14e-12` |
| `R15JJ` | 15 | `3.24688794` | `3.25841202` | `3.25917923` | `3.25917923` | `2.28e-12` |
| `G30` | 30 | `3.25029249` | `3.25865866` | `3.25905258` | `3.25905258` | `2.05e-12` |
| `R40` | 40 | `3.25182810` | `3.25873087` | `3.25900190` | `3.25900190` | `4.89e-13` |
| `R55` | 55 | `3.25343717` | `3.25878410` | `3.25895226` | `3.25895226` | `8.48e-12` |
| `R75` | 75 | `3.25486300` | `3.25881663` | `3.25890957` | `3.25890957` | `2.94e-12` |
| `R170` | 170 | `3.25770927` | `3.25884007` | `3.25884409` | `3.25884409` | `7.28e-12` |

### Certified JSR Brackets (`Gamma_2` & `S_3b`)

| Family | `max_single` | Best `L<=4` / `L2_all` | `lyap_ub` | `lp1_ub` | `lp2_ub` |
|---|---:|---:|---:|---:|---:|
| `Gamma2_R5` (`77` mats, `16` cert) | `3.25786597` | **`3.25802074`** (`L2_all`) | `3.45525071` | `4.05842443` | `3.62103731` |
| `Gamma2_R170` (`97` mats, `16` cert) | `3.25883199` | **`3.25884007`** (`L2_all`) | `3.26654117` | `3.27996014` | `3.26937900` |
| `S3b_R5` (`12` mats) | `3.25808261` | **`3.25809714`** (`L=4`) | verified | `3.26168312` | verified |
| `S3b_R170` (`12` mats) | `3.25882312` | `3.25882312` | verified | **`3.25884866`** | verified |

*(Full numbers, matrices, and `S_3b` anchor table in [`part1_results.json`](part1_results.json).)*

## 2. Part 2 — Graph-Level Transfer Matrices $H \boxtimes \overline{H} \boxtimes C_7$ (`k=1`)

Because $\operatorname{JSR}(\mathcal{M}(H)) \le \Theta(C_7)$ strictly for every valid family $\mathcal{M}(H) \subseteq \mathcal{I}(H \boxtimes \overline{H} \boxtimes C_7)$, graph-level switching matrices form a genuine non-Perron lower-bound engine.

| `H` | `\|V\|` | `\|Aut\|` | `base` (opt/sub) | `aut_cls` | `max_single` | `L2` | `L4` (top 8) | `lyap_ub` | `lp1_ub` | `global_LP_ub` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `P4` | 112 | 2 | 17 (29/0) | 23 | `3.000000` | `3.000000` | `3.000000` | `4.000000` | `6.000000` | `6.000000` |
| **`C5`** | 175 | 10 | 22 (29/0) | 105 | `3.000000` | **`3.162278`** | **`3.162278`** | **`3.268738`** | `4.000000` | `7.000000` |
| `H6` | 252 | 2 | 23 (29/0) | 39 | `3.000000` | `3.000000` | `3.000000` | `4.309114` | `9.000000` | `9.000000` |
| `C7` | 343 | 14 | 22 (22/1) | 173 | `3.000000` | `3.000000` | `3.000000` | `3.580341` | `7.582576` | `10.000000` |

*Scope note on `G_{C5}`:* `verify_move5.py` independently verified 0-conflict independence for the top 6 saved witnesses (including `uniform_aut @ rand_mat_2_aut` giving `3.073471 > 3.0`), and a direct check confirmed 0 conflicts across all 45 composed pairs of `rand_mat_2` with its $D_5$-conjugate `(3,4,0,1,2)` (`3.071020 > 3.0`). Pair `[2, 23]` (`sqrt(10) = 3.162278`) comes from the 105-matrix `Aut`-closed pool checked at harvest time in `part2`.

## 3. Verdict & Next Direction

- **No corridor move from $(\Sigma_7, \sep)$:** Weighted Lovász ceiling `th_w(H_7; R170)^{1/170} = 3.25884409` leaves only `4.02e-6` headroom above `C_2(R170)`, and `Cycle24A` `hetGao` pumping cannot asymptotically exceed $\lambda_J$ of its auxiliary codes.
- **Live non-Perron JSR engine confirmed on `C_5 ⊠ C_5bar ⊠ C_7`:** `stage22`'s `3.0` claim is refuted by explicit 0-conflict `L=2` switching (`3.073471` saved / `3.162278` `Aut`-closed), with `lyap_ub = 3.268738` still **above** `C24A d=700` (`3.258841`). Pushing `G_{C5}` (fuller `k=1` harvest + deeper `L <= 8` / invariant-polytope JSR on `wick`, and `k=2` `C_5 ⊠ C_5bar ⊠ C_7^2`) is a concrete, non-Perron lower-bound follow-up orthogonal to `S1`.
