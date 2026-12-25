# Move 49 — `S4` Closure (`(Q_H^+)^2` in `[17,20]`, `Q_H^+ × C_7^2`, `Q_H^3`, `H`-Coset `graphop`) & Random-Set-Immune `s > u_1` (`C_1/SP`, Danskin, Scoped `T1-2` `W(y)/U^3`)

| Field | Value |
| :--- | :--- |
| Status | closed (`49A`: `DEP_QHP_COSET_LIFT_CHECK_GRAPHOP` · `49B`: `C1_GE_0_SURVIVES_S_GT_U1` / `CLOSE_T1_2_WY_U3` · Verify: **`35/35 PASS, 0 FAIL`**) |
| Started | 2026-12-25 |
| Question | Move 49 (Conv 11 §6): Close `S4` `(Q_H^+)^2` $\alpha \in [17,20]$, search `Q_H^+ × C_7^2` / `Q_H^3`, and run the `H`-coset `graphop` census (`49A`); audit random-set-immune $s > u_1$ (`C_1 >= 0`, `SP`, Danskin, `I_3686`/`I_12143` detachment) and scoped `T1-2` `W(y)/U^3` diagnostic (`49B`) on `wick` 32c CPU. |
| Builds on | Convocation 11 (`efab448b8`, [`06_A2_conv11_trajectory_blueprint.md`](../2026-12-25_convocation11-post-move46-contradiction-trajectory-review/memos/06_A2_conv11_trajectory_blueprint.md)), Move 48 (`3d3c9acdd`, `RIG_UB((Q_H^+)^2, 20.5) < 0`), Move 47 (`f1654a7fb`), Move 41A (`17`-vertex seed) |
| Assumption it breaks | **49A:** Replaces unstructured `662M`-node BnB with `8`-clique fiber MILP + tests `H`-coset action convergence on real $C_7^d$ witnesses. **49B:** Breaks the `T4-KILL-1` $s=u_1$ random-set phase transition by operating strictly at $s > u_1$ ($3\vartheta_7/7 = 1.4219$), and stress-tests `T1-2`'s non-factorizable $W(y)=I-F(y)$ / Gowers-$U^3$ interface against true $p=1$ `I_3^ch(f)` and non-uniform `P_4/P_5`. |
| Hardware / Hygiene | Remote `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3`, `gcc 15.2.0`), wiped afterward (**`WICK_CLEAN`**). Local verifier single-threaded `-B -W error`. **Zero-matmul AST:** `3` files, `22,409` nodes, **`0` violations** (Python + embedded C99). `scipy.optimize.milp` (`HiGHS`) tagged `[EXT-CONIC]`. |

## Summary of Results

### 49A — `S4` Closure & `H`-Coset `graphop` Census (`m49a_s4_qhp_exact_and_graphop_wick.py`, `429.51 s`, `DEP_QHP_COSET_LIFT_CHECK_GRAPHOP`)

- **Family & Controls:**
  - `Q_H` (`deg=26, non=22`, IS `{0:1, 1:49, 2:539, 3:1372, 4:735, 5:0}`), `Q_H^+` (`deg=32, non=16`, IS `{0:1, 1:49, 2:392, 3:637, 4:294, 5:0}`, `6` antipodal added edges, max cliques `{6:882, 7:2261, 8:147}`).
  - Controls passed: `C_5^2` ILS `= 5`, `Q_H^2` ILS `= 21` (`0` edges), `C_7^2` clique-MILP `= 10` (`n_vars=40, n_cliques=37`), true `C_5^6` `I_3(f)` `p=5`, `I_3^{ch}(f)` `p=1`.
- **`(Q_H^+)^2` (`2,401v`) bracket: `[17, 20]`** (`exact_proved=False`, **no contradiction** with Move 48B `RIG_UB(20.5) < 0`):
  - C99 32c ILS (`15 s`, seeded from Move 41A `17v`): `lb = 17` (`0` edges, witness saved in `m49a_out.json`).
  - `[EXT-CONIC]` `HiGHS` MILP fixing `(0,0)` (`n_vars=1,312, n_rows=11,058`: `294` `8`-clique fiber cuts + `10,764` product `8×8` cliques covering 100% of edges, `0` greedy cliques needed): `LP_rel = 22.217391` (`37.25 s`); hit `240 s` time limit (`status=1`) at `mip_lb = 17, mip_ub = 22.0`. Combined with Move 48B's rigorous `RIG_UB(20.5) < 0`: **`17 <= alpha((Q_H^+)^2) <= 20`**.
- **Coset-structured ILS searches:**
  - `Q_H^+ × C_7^2` (`2,401v`): **`|W| = 43` -> explicit lift `301` in `C_7^5`** (`0` edges verified; vs Move 38C/40B `Q_H × C_7^2 = 48` / `336`).
  - `Q_H^3` (`117,649v`, on-the-fly `uint64` adj): **`|W| = 84`** (`0` edges, stalled at seed `84 = 21 × 4` vs benchmark `21^{3/2} = 96.23`).
- **`H`-coset `graphop` / action-convergence census (`H = <(1,2,3)>`, local = `L_inf(x_{-T}, y_{-T}) <= 1`, uniform `S_add/(S_add + S_{Q_H^+ non}) = 6/22 = 0.2727`):**

| Witness | $M$ | Triples | `ent_norm` mean | `coll` mean | `loc_sadd_cond` | Local 4-bucket fracs (`{0}, non+, S_add, Q_H`) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `C7^3_I33` | 33 | 1 | `0.8337` | `1.0248` | **`0.2763`** | `[0.0114, 0.3523, 0.1345, 0.5019]` |
| `C7^5_I367` | 367 | 10 | `0.9940` | `0.0451` | **`0.2677`** | `[0.0172, 0.3621, 0.1324, 0.4883]` |
| `C7^6_I1120` | 1,120 | 20 | `0.9946` | `0.0408` | **`0.2684`** | `[0.0173, 0.3547, 0.1302, 0.4978]` |
| `C7^7_I3686` | 3,686 | 35 | `0.9862` | `0.0785` | **`0.2530`** | `[0.0187, 0.3601, 0.1220, 0.4992]` |
| `C7^8_I12143` | 12,143 | 56 | `0.9908` | `0.0643` | **`0.2452`** | `[0.0224, 0.3561, 0.1157, 0.5058]` |
| `C5^6_I3f_p5` | 125 | 20 | `0.8606` | `0.9920` | — | `[0.0703, 0.2703, 0.0000, 0.6594]` |
| `C5^6_I3ch_p1` | 125 | 20 | `0.8768` | `0.9278` | — | `[0.0614, 0.2622, 0.0000, 0.6764]` |
| `null_C7^3` (5×) | 27.2 | 1 | `0.7823` | `1.4839` | `0.2621` | — |
| `null_C7^5` (5×) | 238.2 | 10 | `0.9721` | `0.2049` | `0.2623` | — |
| `null_C7^6` (5×) | 695.4 | 20 | `0.9904` | `0.0738` | `0.2650` | — |

- All `8` `Q_deg=26` lines on `I_1120` have `ent_norm_mean` in `[0.99415, 0.99608]` (`coll_mean` in `[0.0308, 0.0443]`).
- **Conv 11 §6 verdict (`DEP_QHP_COSET_LIFT_CHECK_GRAPHOP`):** Because `alpha((Q_H^+)^2) <= 20`, `Q_H^3` stalled at `84`, and `Q_H^+ × C_7^2` dropped `48 -> 43`, deprioritize `Q_H^+` coset-lifting as an equality path and pivot `S4` away from `H`-fibered seeds. *(Note the mild monotone drop `0.2763 -> 0.2452` in `loc_sadd_cond` on $I_3..I_8$ below `6/22 = 0.2727` and nulls `0.2621..0.2650`.)*

### 49B — Random-Set-Immune `s > u_1` (`C_1/SP`, Danskin) & Scoped `T1-2` Diagnostic (`m49b_s_gt_u1_and_t1_2_wick.py`, `276.16 s`)

- **Part 1 — `s > u_1` (`C1_GE_0_SURVIVES_S_GT_U1`):**
  - Controls exact: `C_5^2`, `C_5^4` (`KF_chiral`, `p=1`), `C_5^6` (`I_3^{ch}(f)`, `p=1`) hit `m(u1+) = 5^{-n/2}`, `Delta = 0`, `min C_1 = +0.0000e+00`; `G_27` hits `min C_1 = +0.0000e+00`, Danskin `5.9179` vs `alpha = 6` (`err = 1.38e-2`).
  - Random-set immunity verified: `s = 0.60` base `(1+2s)vt_7/7 = 1.0427` (`n=100: 65.4×`); `s = 1.0` base `= 1.4219`.
  - **`C_7^{1..6}`:** `C_1 >= 0` **and** `Delta_n(s) <= F_s(Lambda_n(s))` hold on **every** grid point!

| Graph | `min C_1` | `s=0.60` `m` | `s=0.60` `kkt` | `s=0.60` `C_1` | `s=0.60` $\Delta$ | `s=0.60` $\Lambda$ | Danskin vs $\alpha^{1/n}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `C7^1` | `+3.3706e-02` | `3.0693e-01` | `9.41e-12` | `+2.1082e-01` | `0.3305` | `0.2300` | `3.0087` vs `3.0000` (`err=2.89e-3`) |
| `C7^2` | `+8.8254e-03` | `9.3257e-02` | `9.49e-12` | `+2.6063e-01` | `0.1815` | `0.1499` | `3.1781` vs `3.1623` (`err=4.98e-3`) |
| `C7^3` | `+2.5221e-03` | `2.8606e-02` | `9.47e-11` | `+2.5699e-01` | `0.1496` | `0.1473` | `3.2056` vs `3.2075` (`err=6.13e-4`) |
| `C7^4` | `+0.0000e+00` | `8.6969e-03` | `3.04e-07` | `+5.2125e-01` | `0.1815` | `0.1499` | `3.1758` vs `3.2237` (`err=1.50e-2`) |
| `C7^5` | `+0.0000e+00` | `2.6467e-03` | `1.11e-05` | `+1.9734e-01` | `0.0445` | `0.0549` | — |
| `C7^6` | `+0.0000e+00` | `8.1688e-04` | `1.40e-05` | `+3.9537e-01` | `0.0866` | `0.0968` | — |

  - **High-$d$ detachment:** `I_3686` (`d=7`) and `I_12143` (`d=8`) are both maximal (`kkt_gap = 0.0` at `s = 1.0`), with exact code-KKT detachment threshold **`s_c = 1.000000`** (`kkt@0.56 = 2.297e-4` and `7.074e-5`).

- **Part 2 — Scoped `T1-2` Diagnostic (`Bucket 12, S29-A3.1, 33-C3`, `CLOSE_T1_2_WY_U3`):**

| Target | $\mu_W$ exact | `u2/l2` MC | `u3/l2` MC | `u3/l2` exact | `W_B0_frac` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `C5^2_I5` | `0.20000` | `0.7069` | `0.9165` | `0.9170` | `1.39e-32` |
| `C5^4_KFch` (`p=1`) | `0.36000` | `0.4822` | `0.6472` | `0.6479` | `1.66e-32` |
| `C5^6_I3f_p5` (`p=5`) | `0.48800` | `0.3739` | `0.5208` | — | `2.05e-32` |
| `C5^6_I3ch_p1` (`p=1`) | `0.48800` | `0.3749` | **`0.4721`** | — | `1.84e-32` |
| `C7^2_I10` | `0.18367` | `0.4760` | `0.7179` | `0.7175` | `0.4838` |
| `C7^3_I33` | `0.23032` | `0.3428` | `0.5742` | `0.5648` | `0.4003` |
| `C7^5_I367` | `0.30124` | `0.2990` | `0.4430` | — | `0.2752` |
| `C7^6_I1120` | `0.39073` | `0.2350` | **`-0.3923`** | — | `0.3634` |
| `C7^7_I3686` | `0.42710` | `0.2765` | **`-0.4167`** | — | — |
| `C7^8_I12143` | `0.46076` | `0.2258` | **`0.4364`** | — | — |
| `P4_u1_min` (non-unif) | `0.99334` | `0.2542` | `0.4378` | **`0.4359`** | `2.22e-13` |
| `P5_u1_min` (non-unif) | `0.99810` | `0.1710` | **`0.4494`** | — | `2.83e-11` |

- **Verdict `CLOSE_T1_2_WY_U3`:** Normalized Gowers-$U^3$ of $W(y) = I - F(y)$ fails to separate `C_7^{6,7,8}` (`0.3923–0.4364`) from non-uniform `P_4/P_5` `u_1`-face minimizers (`0.4359–0.4494`) or true $p=1$ `C_5^6 I_3^{ch}(f)` (`0.4721`), closing the `W(y)/U^3` interface cleanly. Meanwhile, `W_B0_frac` sharply separates `C_5` (`<= 2.05e-32`) / `P_4, P_5` (`<= 2.83e-11`) from real `C_7` codes (`0.275–0.484`). *(Note: `C_7^{6,7}` MC `u3/l2` are negative signed 8th roots of negative cube expectations; `max_err` vs exact across all `5` exact-`U^3` rows is `0.0093`.)*

## Files & Independent Verification

- Scripts: [`m49a_s4_qhp_exact_and_graphop_wick.py`](m49a_s4_qhp_exact_and_graphop_wick.py) (`9,840` nodes, `0` viol), [`m49b_s_gt_u1_and_t1_2_wick.py`](m49b_s_gt_u1_and_t1_2_wick.py) (`8,614` nodes, `0` viol)
- Outputs: [`m49a_out.json`](m49a_out.json), [`m49b_out.json`](m49b_out.json)
- Independent verifier: [`checks/verify_move49.py`](checks/verify_move49.py) (zero shared code, pure stdlib, local 1t `-B -W error`): **`35/35 PASS, 0 FAIL`** (`3` files, `22,409` AST nodes, `0` violations).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `49A`: `(Q_H^+)^2` bracket `[17, 20]`, `Q_H^+ × C_7^2 >= 43` (lift `301`), `Q_H^3 >= 84` | verified witnesses + M48B `RIG_UB` | `m49a_out.json` | `verify_move49.py` (`35/35`) | `C_5^2=5, Q_H^2=21, C_7^2 MILP=10` |
| `49A`: `H`-coset `loc_sadd_cond` declines `0.2763 -> 0.2452` (`I_3..I_8` vs `6/22=0.2727`) | measured | `m49a_out.json` | `verify_move49.py` (`35/35`) | `C_5^6 I_3(f) p=5, I_3^ch(f) p=1` |
| `49B`: `C_1 >= 0` & `Delta <= F_s(Lambda)` survive on `C_7^{1..6}` at $s > u_1$ (`s_c=1.0` on `I_3686/I_12143`) | numerical (KKT-certified) | `m49b_out.json` | `verify_move49.py` (`35/35`) | `C_5^{2,4,6}=5^{-n/2}, G_27 Danskin~6` |
| `49B`: `T1-2` `W(y)/U^3` closed (`CLOSE_T1_2_WY_U3`: `0.4364 < 0.4494 < 0.4721`) | measured | `m49b_out.json` | `verify_move49.py` (`35/35`) | `C_5^6 I_3^ch(f) p=1, P_4/P_5` |

## Closing Summary

- **Corridor unchanged:** `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open).
- **Convocation 11 blueprint complete (Moves 47–49):** Closed `T4-C11-1`/`F16-C1`, `T4-KILL-1`, `T1-2` (`W(y)/U^3`), and deprioritized `Q_H^+` coset-lifting; preserved two crisp surviving fronts: (1) Branch A random-set-immune **`s > u_1`** (`C_1 >= 0`, `SP`/Danskin, plus exact `W_B0_frac` face separation); (2) `S2` custom 32c C99/OpenMP ADMM for Stage 29 `d=3` $\overline{C}_7^3 / C_7^3$ (`B_3`-orbit symmetry) and non-$H$-fibered `S4` search.
