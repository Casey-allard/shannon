# r2_p4_w05 — `d=8` Record Push (`>12,143` in $C_7^{\boxtimes 8}$)

**Best verified independent set:** `M = 12,143` (rate `3.2399682127669966`; **no `M >= 12,144` witness found**).

## Proved / Exact Arithmetic Results

1. **Double-method verification of `d8_stage21_12143.txt` (`double_verify_d8.py`, `script.py`):**
   - `M = 12,143`, unique `12,143`, `exact_ok = true`.
   - Method 1 ($2^8$-cube packing): `max_count = 1`, `collisions = 0`, covered `3,108,608 / 5,764,801` (`53.9239%`).
   - Method 2 (separable 1D cyclic dilation): `occ_min_deg = occ_max_deg = 1`, `uncovered_deg0 = 0` (**maximal**), `deg1_noncode = 2,194`, `deg2_noncode = 41,279`.
2. **Exact local optimality certificates on `d8_stage21_12143.txt`:**
   - Exact `1 -> 2` scan over all `2,194` non-code `deg == 1` vertices: **`0` swaps** (`326` owners with `>= 2` private neighbors, max `3`, all mutually adjacent). Slack distribution is heavily skewed: `1,298 / 2,194` (`59.2%`) lie on the 5 `S_0 (341)` fibers (`795` on `S_3`, `60` on `S_4`, `21` on `S_3∪S_4`, `20` on `S_2`, `0` on `S_1`).
   - Exact `2 -> 3` scan (`d8_lns.cpp`) over all `32,793` unique code-vertex pairs sharing a `deg == 2` vertex (`max_nc = 10`, **`0` skipped**): **`0` wins**.
3. **Exact $C_5$-coupled factorization of `d8_stage21_12143.txt`:**
   - `67` distinct 3D prefixes (`3` carry `S_3 ∪ S_4`), expanding to **`70` active `(state, 3D)` pairs** in $C_5 \boxtimes C_7^{\boxtimes 3}$ (conflict iff $d_\infty(u,v)\le 1$ and $d_{C_5}(a,b)\ne 1$).
   - State counts `n = [5, 5, 10, 28, 22]`, 5D fiber sizes `|S| = [341, 26, 8, 359, 8]`, `M = 5(341+26) + 28(359) + 22(8) + 10(8) = 12,143`.
   - Exact identities: `S_0 ∪ S_1 = W_A (367)`, `S_3 ∪ S_4 = W_B (367)`, `S_3 ∪ S_2 = W_C (367)`, `S_1 = N[S_4] ∩ W_A`, `W_A ∩ N[S_4] ∩ N[S_2] = ∅`, `|N[S_4] ∩ N[S_2]| = 956 / 16,807`.
   - `W_A`, `W_B`, `seed_d5_367`, and staged `W55555_M367` are 4 distinct `367`-sets in $C_7^{\boxtimes 5}$ (`|W_A ∩ W_B| = 32`, `|W_A ∩ seed_d5_367| = 4`, `|W_A ∩ W55555| = 6`).
4. **Exact all-`16,807`-vertex HiGHS MILP optimality on `(W_A, W_B)`:**
   - `(W_A fixed, W_B swappable)`: only `10` self-conflict-free vertices in all of $\mathbb{Z}_7^5$ (`deg_{W_B} = [1×7, 2×3]`); provably optimal `10|S_2| - 6|S_4| = 32` (`M = 12,143`), and `13|S_2| - 9|S_4| = 32` (`M = 12,143`) on the alternate catalyst `[6, 6, 13, 27, 18]`.
   - `(W_B fixed, W_A swappable)`: `10` self-conflict-free vertices (`deg_{W_A} = [1×7, 5, 5, 6]`); provably optimal `10|S_2| - 6|S_4| = 20` (`M = 12,131`).
   - Exhaustive MILP scan of all `10` single `1 -> 1` swaps of `W_A`, all `7` of `W_B`, and all `70` `(W_A', W_B')` pairs: max `M = 12,143` (note: `W_A` and `W_B` share the exact two swap destinations `(5,0,5,3,6)` and `(5,3,6,4,2)`).
5. **Exact conflict-verified new $C_5 \boxtimes C_7^{\boxtimes 3}$ catalysts:**
   - `best_catalyst.txt`: `70` vertices, `[6, 6, 13, 27, 18]`, exact `0` conflicts, `M = 12,111 + 4a = 12,143` for `a = 8` (different weight vector `13|S_2| - 9|S_4|`).
   - `cat_sym8.txt`: `71` vertices, `[18, 11, 10, 15, 17]`, exact `0` conflicts, `SYM_8` (`[359,8,8,359,8]`) score `12,151` (`n_0+n_3=33`, `n_1+n_2+n_4=38`).

## Numerical Search Results (All `<= 12,143`)

- **Stronger catalysts discovered (SA, `c5_catalyst_search.cpp`):** unweighted $\alpha(C_5 \boxtimes C_7^{\boxtimes 3}) \ge 72$ (`[16, 16, 14, 13, 13]`); `SYM_8` = `12,159` (`72` verts, `[17, 12, 11, 16, 16]`, yielding `M = 12,111 + 6a` — `a >= 6` hits `12,147` if a matching symmetric 5-set family exists); `PUSH_27` (`[11,10,12,22,16]`) = `12,144`; `PUSH_17` (`[11,10,14,22,13]`) = `12,144`.
- **Direct $C_7^{\boxtimes 8}$ LNS (`d8_lns.cpp`):** `40,000` outer iterations (`24,021` plateau moves, `12,105` ball/fiber accepts): best `12,143`.
- **Core residual graph $\mathbb{Z}_7^8 \setminus N[\text{core}]$ (`core = 11,757`, `shell = 386`):** `5,470` vertices, `168,260` edges (1 component). 4-core ARW/ILS (`solve_core_res.cpp`, `2.5M` iters each): warm starts held `386` (`12,143`); random starts climbed to `380` and `384` (`12,141`).
- **Shell-slice HiGHS MILPs (`20s` per-component cap):** `rel_S1` (`301` free, `39` comps), `rel_S2` (`264` free, `21` comps), `rel_S4` (`1,640` free, `5` comps), `rel_S1_S2` (`818` free, `1` comp), `rel_S2_S4` (`3,824` free, `5` comps `[956,956,956,478,478]`), `rel_S1_S4` (`2,662` free, `1` comp): all returned `12,143`.
- **5D co-evolution / LNS (`c5_5set_search.cpp`, `c5_3set_fixed_WA.cpp`, `co_evolve_ab.cpp`):** reached `S_3=358, S_4=9, S_2=8` (`12,137`, 1 vertex short of `12,147`) and `good1 = 9` (`a = 6`), best `12,143`.

## Killed / Open

- **Refuted route:** modifying `(S_4, S_2)` on fixed `(W_A, W_B)` (or any single `1->1` swap pair of them) cannot exceed `M = 12,143` (exact all-`16,807`-vertex MILP).
- **Promising open route for next pass:** finding a symmetric 5-set family in $\mathbb{Z}_7^5$ matching `cat_sym8.txt` (`12,151`) or `[17, 12, 11, 16, 16]` (`12,159`), or solving the `5,470`-vertex core residual graph / releasing one `S_0` fiber (`59.2%` of all `deg==1` slack) with deeper branch-and-bound / CP-SAT.
