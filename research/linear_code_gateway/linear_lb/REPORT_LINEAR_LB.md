# Track B (`linear_lb/`): 16-Thread CPU C++17+OpenMP AVX-512 SIMD/SWAR Distinct-Subset-Sum Forge Report

## 1. Executive Summary
- **Hardware & Hygiene:** CPU-only on AMD Ryzen 9 9950X (`OMP_NUM_THREADS=16`, AVX-512 BW/VL/F, zero GPU usage). Compiled with `g++ -O3 -march=native -fopenmp -std=c++17 -Wall -Wextra -Werror` (0 warnings); all compiled binaries and scratch files deleted immediately after execution.
- **Bit-Exact Verification Gate:** **100% PASS** (`inc == split == naive`) across 1,000 random moves at `[5,3]_7`, `[10,6]_7`, `[13,8]_7`, `[18,11]_7`, plus 10 random moves at `[23,14]_7`.
- **Cold Calibration Gate:** **100% PASS** (`n_bad = 0`, verified over 100% of projective $\delta$'s in Python) in `< 1 ms` each on `[5,3]_7`, `[10,6]_7`, and `[12,7]_7`.
- **Major Structural Discovery (Indecomposability):** Cold-start `n_bad = 0` codes at rate $\le 3/5$ do **NOT** collapse onto direct sums of $H_5 = [5,3]_7$! Exact matroid connectivity (Tutte/Oxley fundamental bipartite graph $G_B(P)$) proves **100% of all cold-start solutions are genuinely indecomposable**: `30/30` at `[10,6]_7`, `30/30` at `[12,7]_7`, and `10/10` at `[15,9]_7`.
- **Frontier Strikes (`[18,11]_7` & `[23,14]_7`) & Sanity (`[13,8]_7`):**
  - **No `n_bad = 0` code was found** above rate $3/5$ (no world record breakthrough).
  - Instead, **all three super-$3/5$ targets** (`[13,8]_7`, `[18,11]_7`, `[23,14]_7`) converged to **`n_bad = 1`** (verified over 100% of all projective $\delta$'s in Python) — exposing a sharp structural `n_bad = 1` wall characterized by weight-2 column collisions (`min_bad_delta_wt = 2`) even after strictly enforcing the 100% lossless weight-1 constraint (`col_good_count[j] >= 1` for all columns $j$).

---

## 2. Engine Architecture & Throughput

Implemented in `linear_lb/linear_code_swar_forge.cpp` and orchestrated/verified by `linear_lb/run_linear_forge.py`:
- **Mod-7 AVX-512 Kernel:** Overflow-safe 64-lane `uint8_t` reduction `vnew = _mm512_min_epu8(vsum, _mm512_sub_epi8(vsum, 7))` and good-coordinate mask `_mm512_cmplt_epu8_mask(_mm512_sub_epi8(v, 2), 4)` (exact for $v \in \{2,3,4,5\}$).
- **Dual-Mode Evaluation:**
  - **$k \le 12$ (`FastIncEval`):** Per-thread L2-resident SoA (`S_row[r][M_pad]` + `good_cnt[M_pad]`, `708 KB` at `[18,11]_7`). Single-entry moves scan only row `i` + `good_cnt` + read-only `sign_col[j]`.
  - **$k \ge 13$ (`FastSplitEval`):** L1d-resident `7 + (k-7)` split-table (`inner_v[9][2240]` = `20.1 KB` per thread at `[23,14]_7`), evaluating all `2,391,484` projective $\delta$'s with zero L3/RAM bandwidth bottleneck.
- **Optimization:** 4 parallel tempering islands $\times$ 4 replicas (16 threads), tabu tenure, greedy cold-replica polish, lexicographic objective `(n_bad, soft_energy = 8*n_g1 + n_g2)`, and 100% lossless `col_good_count[j] >= 1` constraint eliminating the trivial all-zero-column `delta_wt = 1` trap.

| Target `[d, k]_7` | Projective $\delta$'s | Time (s) | Total Evals | Throughput (16 threads) | Projective $\delta$-checks / sec |
|---|---:|---:|---:|---:|---:|
| `[13, 8]_7` | `3,280` | `20.00` | `862,935,437` | **`43.14 M/s`** | `141.5 G/s` |
| `[18, 11]_7` | `88,573` | `180.00` | `473,885,230` | **`2.63 M/s`** | `233.2 G/s` (`41.97T` total) |
| `[23, 14]_7` | `2,391,484` | `120.01` | `4,871,040` | **`40.59 k/s`** | `97.1 G/s` (`11.65T` total) |

---

## 3. Cold Calibration & Indecomposability Results

### Cold Calibration Gate (`--init 0`, Cold Random)
| Code | `n_bad` (Python Verified) | Proj $\delta$'s Checked | Time | `dual_dmin` | Matroid Components | Indecomposable? | Artifact |
|---|---:|---:|---:|---:|---|---|---|
| `[5, 3]_7` | `0` | `13` | `< 0.001s` | `4` | `[[5, 3]]` | **Yes** | `cal_5_3.json` |
| `[10, 6]_7` | `0` | `364` | `< 0.001s` | `5` | `[[10, 6]]` | **Yes** | `cal_10_6.json` |
| `[12, 7]_7` | `0` | `1,093` | `< 0.001s` | `5` | `[[12, 7]]` | **Yes** | `cal_12_7.json` |

### Exact Matroid Indecomposability Diagnostic
Using the exact Tutte/Oxley theorem ($H = \ker([I_r \mid A])$ is direct-sum indecomposable iff the fundamental bipartite graph $G_B(P)$ with edge $(i, j) \iff A[i,j] \neq 0$ is connected):

| Code | Rate $k/d$ | Cold Runs | `n_bad = 0` Found | Indecomposable | Decomposable | Decomposition Histogram |
|---|---:|---:|---:|---:|---:|---|
| `[10, 6]_7` | `0.6000` | `30` | `30 / 30` | **`30`** | `0` | `{'[10,6]': 30}` |
| `[12, 7]_7` | `0.5833` | `30` | `30 / 30` | **`30`** | `0` | `{'[12,7]': 30}` |
| `[15, 9]_7` | `0.6000` | `10` | `10 / 10` | **`10`** | `0` | `{'[15,9]': 10}` |

**Conclusion:** Genuinely indecomposable edge-free linear codes over $\mathbb{F}_7$ are abundant (100% of cold-start solutions at `[10,6]_7`, `[12,7]_7`, and `[15,9]_7`).

---

## 4. Frontier Strikes & Sanity Strike Results

| Target | Base $7^{k/d}$ | Lovász Slack $E_{\mathrm{Lov}}$ | Min `n_bad` (Verified) | `soft_energy` | `min_bad_wt` (`delta_wt`) | `dual_dmin` | Per-Family Best `n_bad` `[F0, F1, F2, F3]` | Matroid Components | Artifact |
|---|---:|---:|---:|---:|---:|---:|---|---|---|
| **`[13, 8]_7`** | `3.311880` | `1.0229` (`2.3%`) | **`1`** | `918` | `3` (`2`) | `3` | `[1, 1, 1, 1]` | `[5,3] ⊕ [5,3] ⊕ [3,2]` | `best_13_8.json` |
| **`[18, 11]_7`** | `3.284345` | `1.1993` (`19.9%`) | **`1`** | `2,255` | `2` (`2`) | `4` | `[1, 1, 1, 1]` | `[8,5] ⊕ [5,3] ⊕ [5,3]` | `best_18_11.json` |
| **`[23, 14]_7`** | `3.268944` | `1.4053` (`40.5%`) | **`1`** | `48,454` | `2` (`2`) | `4` | `[333, 1, 68, 399]` | `[23,14]` (indecomp.) | `best_23_14.json` |

*(Families: `F0` = cold random, `F1` = melted $H_5^{\oplus m} \oplus H_2 + \text{extra col}$, `F2` = quasi-cyclic/Toeplitz/skew-circulant/block-twisted, `F3` = balanced-weight $d^\perp \ge 3$.)*

### Structural Interpretation of the `n_bad = 1` Wall Above Rate `3/5`
1. **Spontaneous Condensation at `[13,8]_7` and `[18,11]_7`:** Even from cold random starts (`F0`), Parallel Tempering spontaneously condensed `[13,8]_7` into `[5,3] ⊕ [5,3] ⊕ [3,2]` (matching Stage 14's `11.8B` GPU plateau `n_bad = 1, min_bad_wt = 3`) and `[18,11]_7` into `[8,5] ⊕ [5,3] ⊕ [5,3]` (`n_bad = 1, min_bad_wt = 2`), where two columns in the `[8,5]` block are exact negatives (`col 2 + col 8 = 0`, giving a single weight-2 bad vector).
2. **Indecomposable `n_bad = 1` at `[23,14]_7`:** From the melted $H_5^{\oplus 4} \oplus H_2 + \text{col } 14$ island (`F1`), the forge reached a matroid-connected `[23,14]_7` code with `n_bad = 1` out of `2,391,484` projective vectors (`min_bad_wt = 2, delta_wt = 2, dual_dmin = 4`).
3. **Diagnostic Takeaway for Next-Generation Searches:** Just as enforcing `col_good_count[j] >= 1` eliminated the trivial weight-1 all-zero-column `n_bad = 1` trap, any future search targeting `n_bad = 0` above rate `3/5` should additionally enforce the 100% lossless **weight-2 non-collision constraint** ($A[:, j_1] \pm A[:, j_2] \notin \{0, 1, 6\}^r$ for all $j_1 < j_2$, i.e., forbidding duplicate/negated/near-duplicate columns) so Parallel Tempering cannot fall into deep `min_bad_delta_wt = 2` `n_bad = 1` wells!

---

## 5. Deliverables & Verification Files
- Source & Orchestrator: `linear_lb/linear_code_swar_forge.cpp`, `linear_lb/run_linear_forge.py`
- Summary JSON: `linear_lb/linear_forge_out.json`
- Calibration JSONs: `linear_lb/cal_5_3.json`, `linear_lb/cal_10_6.json`, `linear_lb/cal_12_7.json`
- Frontier & Sanity JSONs: `linear_lb/best_13_8.json`, `linear_lb/best_18_11.json`, `linear_lb/best_23_14.json`
