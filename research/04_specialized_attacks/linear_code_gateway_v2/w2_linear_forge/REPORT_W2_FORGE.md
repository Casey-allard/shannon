# Track B Report: Weight-2 Non-Collision AVX-512 Distinct-Subset-Sum Forge (`w2_linear_forge`)

## 1. Executive Summary
We built, verified, and executed the upgraded CPU-only 16-thread C++17 + OpenMP + AVX-512 **Weight-2 Non-Collision Distinct-Subset-Sum Forge** ([linear_code_w2_forge.cpp](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/linear_code_w2_forge.cpp), orchestrated by [run_w2_forge.py](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/run_w2_forge.py)) on an AMD Ryzen 9 9950X (16 threads, AVX-512, zero GPU).

Key outcomes (100% zero-sampling Python-verified over ALL $(3^k - 1)/2$ projective ternary vectors; consolidated JSON in [w2_forge_out.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/w2_forge_out.json)):
- **Bit-Exact Self-Test Gate (`--mode selftest`):** **100% PASS** across 1,000 random 1-entry + 2-entry moves each at $[5,3]_7, [10,6]_7, [13,8]_7, [18,11]_7$, 10 moves at $[23,14]_7$, and all 4 initialization families `F0..F3` (`inc == split == naive`, incremental `W2Tracker` exact).
- **Cold Calibration Gate (`--init 0`, zero Markov-chain jamming):** **100% PASS** — all four calibration targets hit `n_bad = 0` (`w1_violations = 0`, `w2_violations = 0`) in **0.4–3.4 ms**, and all four are **matroid-indecomposable**.
- **Sanity Strike $[13, 8]_7$ (60s, 16T):** Reached **`n_bad = 1`** / `3,280` (`w1 = 0, w2 = 0`, `min_bad_delta_wt = 3`, `dual_dmin = 4`, `49.61 M/s`, `2,976,729,057` evals) across all 4 families (`family_best_bad = [1, 1, 1, 1]`).
- **Frontier Strike 1 $[18, 11]_7$ (300s, 16T):** Reached **`n_bad = 1`** / `88,573` (`w1 = 0, w2 = 0`, `min_bad_delta_wt = 3`, `dual_dmin = 4`, `3.22 M/s`, `965,626,706` evals) across all 4 families (`family_best_bad = [1, 1, 1, 1]`).
- **Frontier Strike 2 $[23, 14]_7$ (240s, 16T):** Reached **`n_bad = 7`** / `2,391,484` (`w1 = 0, w2 = 0`, `min_bad_delta_wt = 3`, `dual_dmin = 4`, `31.48 k/s`, `7,556,106` evals), **100% matroid-indecomposable** (`[[23, 14]]`), `best_family = F1` (`family_best_bad = [34, 7, 29, 27]`).
- **World-Record Status:** `world_record_breakthrough = false` (no `n_bad = 0` found at $[13,8]_7, [18,11]_7,$ or $[23,14]_7$).

---

## 2. Engine Architecture (`linear_code_w2_forge.cpp`)
1. **100% Lossless Hard Weight-1 + Weight-2 Non-Collision Invariant (`W2Tracker`):**
   - Maintains `col_good[j] >= 1` ($\forall j$) and symmetric `pair_plus[j1][j2] >= 1`, `pair_minus[j1][j2] >= 1` ($\forall j_1 < j_2$) incrementally in $O(k)$ time per move.
   - `enforce_w1_w2_clean(M, rng)` repairs any initial matrix from all 4 families (`F0` cold random, `F1` melted $H_5^{\oplus m} \oplus H_2$ + extra cols, `F2` indecomposable-seeded lift from $[10,6]_7 / [12,7]_7 / [15,9]_7$, `F3` balanced-weight high-`dual_dmin >= 4`) to 100% W1/W2-clean before search begins.
2. **Barrier-Tunneling Move Set:**
   - Single-entry moves with $O(k)$ W1/W2 pre-filter before AVX-512 evaluation.
   - 2-entry same-column coupled moves (`~25%` share) evaluated in a **single AVX-512 pass** (sharing the `sign_col` and `good_cnt` loads across both rows) to tunnel through `pair_good == 1` locks.
   - Targeted bad-delta WalkSAT / min-conflict moves (`~25%` share on cold/mid replicas when $1 \le n_{\mathrm{bad}} \le 64$) collecting up to 64 currently bad projective deltas, testing all W1/W2-valid values on a support column (and falling back to coupled 2-entry moves on the same column if needed).
   - Deep-stall full-column W1/W2-clean resampling targeting a column in a bad delta's support.
3. **Deadlock-Free OpenMP Parallel Tempering:**
   - Worker threads signal early `n_bad == 0` via `found_zero` and break out to the epoch barrier; only the `#pragma omp single` block updates `stop_flag`, guaranteeing barrier synchronization across all 16 threads.

---

## 3. Cold Calibration Gate Results (`--init 0`, 16 Threads)
All four targets reached `n_bad = 0` in `< 0.004s` (proving zero Markov-chain jamming under the hard Weight-2 invariant):

| Target | JSON File | `n_bad` | `w1 / w2` | Proj. Checked | Elapsed (s) | Total Evals | Speed (M/s) | `dual_dmin` | Indecomposable | Components |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $[5, 3]_7$ | [cal_w2_5_3.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/cal_w2_5_3.json) | `0` | `0 / 0` | `13` | `0.000612` | `0` | `0.000` | `4` | `true` | `[[5, 3]]` |
| $[10, 6]_7$ | [cal_w2_10_6.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/cal_w2_10_6.json) | `0` | `0 / 0` | `364` | `0.000423` | `2,043` | `4.835` | `4` | `true` | `[[10, 6]]` |
| $[12, 7]_7$ | [cal_w2_12_7.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/cal_w2_12_7.json) | `0` | `0 / 0` | `1,093` | `0.000733` | `16,258` | `22.180` | `5` | `true` | `[[12, 7]]` |
| $[15, 9]_7$ | [cal_w2_15_9.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/cal_w2_15_9.json) | `0` | `0 / 0` | `9,841` | `0.003418` | `61,374` | `17.955` | `4` | `true` | `[[15, 9]]` |

---

## 4. Sanity & Frontier Strike Results (16 Threads, 4 Families `F0..F3`)

| Target | JSON File | Base ($7^{k/d}$) | $E_{\mathrm{Lov}}$ | `n_bad` | `w1 / w2` | `min_bad_wt` (`delta_wt`) | `dual_dmin` | Indecomposable | Components | Best Fam | `family_best_bad` | Elapsed (s) | Total Evals | Speed |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :--- | :---: | :---: | :---: |
| $[13, 8]_7$ | [best_w2_13_8.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/best_w2_13_8.json) | `3.311771` | `1.023393` | `1` | `0 / 0` | `3` (`3`) | `4` | `false` | `[[8, 5], [5, 3]]` | `F0` | `[1, 1, 1, 1]` | `60.003` | `2,976,729,057` | `49.61 M/s` |
| $[18, 11]_7$ | [best_w2_18_11.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/best_w2_18_11.json) | `3.284345` | `1.199257` | `1` | `0 / 0` | `3` (`3`) | `4` | `false` | `[[8, 5], [5, 3], [5, 3]]` | `F0` | `[1, 1, 1, 1]` | `300.029` | `965,626,706` | `3.22 M/s` |
| $[23, 14]_7$ | [best_w2_23_14.json](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway_v2/w2_linear_forge/best_w2_23_14.json) | `3.268944` | `1.405343` | `7` | `0 / 0` | `3` (`3`) | `4` | `true` | `[[23, 14]]` | `F1` | `[34, 7, 29, 27]` | `240.045` | `7,556,106` | `31.48 k/s` |

### Exact `bad_delta_wt_hist` & Move Statistics
- **$[13, 8]_7$** (`3,280` projective deltas verified):
  - `bad_delta_wt_hist`: `wt=3: 1` (all other weights `1, 2, 4..8` are `0`).
  - `move_stats`: `single_evals = 531,187,385`, `double_evals = 326,630,279`, `walksat_evals = 2,118,911,393`, `resample_cols = 1,466`.
- **$[18, 11]_7$** (`88,573` projective deltas verified):
  - `bad_delta_wt_hist`: `wt=3: 1` (all other weights `1, 2, 4..11` are `0`).
  - `move_stats`: `single_evals = 182,768,793`, `double_evals = 89,487,186`, `walksat_evals = 693,370,727`, `resample_cols = 1,178`.
- **$[23, 14]_7$** (`2,391,484` projective deltas verified):
  - `bad_delta_wt_hist`: `wt=3: 2`, `wt=4: 2`, `wt=5: 1`, `wt=6: 2` (all weights `1, 2, 7..14` are `0`).
  - `move_stats`: `single_evals = 3,702,348`, `double_evals = 3,677,742`, `walksat_evals = 176,016`, `resample_cols = 972`.

---

## 5. Key Structural Diagnostic Findings
1. **Hard Weight-2 Invariant Completely Eliminates Weight-1/Weight-2 Traps Without Jamming:** Every calibration code hit `n_bad = 0` in `0.4–3.4 ms`, and every frontier strike maintained `w1 = 0, w2 = 0` across billions of moves while pushing `min_bad_delta_wt` up to `3`.
2. **Exact Characterization of the `n_bad = 1` Attractor at $[13, 8]_7$ and $[18, 11]_7$:** Both `[13, 8]_7` and `[18, 11]_7` converged across **all 4 families** (`[1, 1, 1, 1]`) to exact direct-sum decompositions:
   - $[13, 8]_7 \to [8, 5]_7 \oplus [5, 3]_7$
   - $[18, 11]_7 \to [8, 5]_7 \oplus [5, 3]_7 \oplus [5, 3]_7$
   In both cases, the sole bad projective delta (`wt = 3`) resides inside the $[8, 5]_7$ block (since $H_5 = [5, 3]_7$ has `0` bad deltas). Thus, eliminating `w2` traps exposed a deeper **direct-sum basin attractor** ($[8, 5]_7 \oplus H_5^{\oplus m}$, `n_bad = 1`) that traps unconstrained local search once it reaches `n_bad = 1`.
3. **Indecomposable $[23, 14]_7$ Near-Miss (`n_bad = 7` / `2,391,484`):** At $[23, 14]_7$, the melted-$H_5$ family `F1` achieved a **100% matroid-indecomposable** code with only `7` bad projective deltas (`99.999707%` edge-free, `dual_dmin = 4`, all bad deltas concentrated in `wt = 3..6`), outperforming `F0` (`34`), `F2` (`29`), and `F3` (`27`).
4. **Verification & Hygiene:** All 7 saved JSON matrices were independently verified in Python over 100% of $(3^k - 1)/2$ projective ternary vectors (exact `w1=0`, `w2=0`, `n_bad`, `bad_delta_wt_hist`, `dual_dmin`, and `matroid_components`). Our compiled binary in `SCR_DIR` was deleted; no read-only paths or `ShannonC7/` were touched.
