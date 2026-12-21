# `p4_w20` — Independent Exact Verifier & Invariant Profiler (Staged Records)

**Pod:** `pod4_witness`  
**Status:** `computer-assisted (exact arithmetic)` (not an upper-bound candidate; `is_candidate: false`, `gate_passed: false`)  
**Code provenance:** Zero-shared-code standalone Python script (`script.py`, stdlib + `numpy` only; zero repo imports). Runs in **4.13 s** under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`.

## Verified Input Files (Read-Only, SHA-256 Pinned)

| Label | `d` | `M` | Path | SHA-256 (first 16) |
|---|---:|---:|---|---|
| `d4_108` | 4 | 108 | `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json` | `491d27b89b605990` |
| `d5_367` | 5 | 367 | `research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json` | `ce245a1ebca732d2` |
| `d6_1109` | 6 | 1109 | `research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt` | `19d5e13f704893c0` |
| `d7_3670` | 7 | 3670 | `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt` | `205476ce9aa28ec5` |
| `d7_3686` | 7 | 3686 | `research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt` | `0ddd040020823bfe` |

## What Is Verified by Exact Arithmetic

Three independent zero-shared-code checks agree on **0 conflicts**, **0 duplicates**, all coordinates in `{0..6}`, and disjoint `2^d`-cube packing `y = 1_{0,1}^d * 1_I ∈ {0,1}` (`sum(y) = 2^d |I|`) for all five records:
- **Method A:** Exact pairwise check across all unordered pairs `{u, v}` (both vectorized `numpy` and pure-Python coord-0-bucketed).
- **Method B:** Exact integer `7^d` shift-add convolution `y = 1_{0,1}^d * 1_I` (`max(y) = 1`, weighted overlap `∑ C(y,2) = 0`).
- **Method C:** Zero-`numpy` pure-Python `bytearray(7^d)` cube-cover occupancy check (`multi_covered_cells = 0`).

### Exact Invariant Summary

| Record | `d` | `|I|` | Conflicts | `|I|^{1/d}` (20d dec) | `|U|` / `7^d` (exact) | `|U|/7^d` | `y` min/max | `y` mean (exact) | `y` pop std | `|Stab_{F_7^d}|` (`dim`) | Affine span |
|---|---:|---:|---:|---|---|---:|---:|---|---|---:|---:|
| `d4_108` | 4 | 108 | 0 | `3.22370979547062575866` | `673/2401` | `0.2802998751` | `0 / 1` | `1728/2401` (`0.7197001249`) | `0.4491456947` | `1` (`0`) | 4 |
| `d5_367` | 5 | 367 | 0 | `3.25786596678351595041` | `5063/16807` | `0.3012435295` | `0 / 1` | `11744/16807` (`0.6987564705`) | `0.4587982840` | `1` (`0`) | 5 |
| `d6_1109` | 6 | 1109 | 0 | `3.21727801325420784924` | `46673/117649` | `0.3967139542` | `0 / 1` | `70976/117649` (`0.6032860458`) | `0.4892156914` | `1` (`0`) | 6 |
| `d7_3670` | 7 | 3670 | 0 | `3.23026393888520263635` | `353783/823543` | `0.4295865547` | `0 / 1` | `469760/823543` (`0.5704134453`) | `0.4950171176` | `1` (`0`) | 7 |
| `d7_3686` | 7 | 3686 | 0 | `3.23227203208943346869` | `351735/823543` | `0.4270997386` | `0 / 1` | `471808/823543` (`0.5729002614`) | `0.4946570043` | `1` (`0`) | 7 |

Exact gaps to `⌊ϑ(C_7)^d⌋ = [3, 11, 36, 121, 401, 1333, 4424]` are `13, 34, 224, 754, 738` respectively.  
Cross-check between the two `d=7` records: `|I_3670 ∩ I_3686| = 10`, `|I_3670 ∪ I_3686| = 7346` (Jaccard `0.001361`).

### Coordinate & Degree Distributions (Exact)

Full per-coordinate residue slice counts (`n_{j,c}`), 1D-fiber occupancies (`0,1,2,3`), vertex Hamming-weight and Hamming-1 degree histograms, pairwise Hamming distance and separating-coordinate (`sep(u,v)`) histograms, internal `C_7^{⊠ d}` degree (all `0`), tight `sep=1` vertex degrees, and per-coordinate pairwise difference-class counts (`{0}, {1,6}, {2,5}, {3,4}`) are recorded in `output.json`. Key structural highlights:

| Record | Slice min–max (empty) | `max/min` | 1D-fiber occ `{0,1,2,3}` (agg) | Pure-func coords | `d_H=1` mean deg | Tight `sep=1` deg min/max/mean |
|---|---:|---:|---|---|---:|---|
| `d4_108` | `15–16` (`0`) | `1.0667` | `{960, 392, 20, 0}` | `c3` | `0.3704` | `20 / 28 / 24.6481` |
| `d5_367` | `46–56` (`0`) | `1.2174` | `{10197, 1781, 27, 0}` | none | `0.1471` | `39 / 51 / 45.4768` |
| `d6_1109` | `21–320` (`0`) | `15.2381` | `{94625, 5812, 373, 32}` | `c5` | `0.8458` | `48 / 86 / 60.3517` |
| `d7_3670` | `367–734` (`0`) | `2.0000` | `{800304, 20788, 2451, 0}` | `c6` | `1.3357` | `45 / 59 / 51.8932` |
| `d7_3686` | `375–734` (`0`) | `1.9573` | `{799153, 22978, 1412, 0}` | none | `0.7661` | `48 / 183 / 64.2420` |

- `d6_1109` is the **only** staged record with triple-occupied 1D fibers (`32` lines, all on coordinate `c4`, which is heavily imbalanced `[43, 167, 195, 96, 267, 21, 320]`).
- `d7_3670` decomposes over `(c0,c1,c2,c3,c6)` into `367` base points, each carrying a size-`10` fiber in `(c4,c5)` drawn from `3` distinct 10-element sets (verified directly by standalone check).

## What Is Only Numerical

- `|I|^{1/d}`, `std(y)`, `log2(|I|)/d`, `ratio_I_to_theta_pow_d`, and `vartheta(C_7)` comparisons (though `|I|^{1/d}` and `std(y)` are computed via 60-digit `Decimal` from exact integer/rational inputs).
- The `fourier_diagnostic_numerical` block (`float64` `numpy.fft.fftn`, Parseval relative error `0.0` in float64):
  - `max_{χ≠0} |x̂(χ)| / M`: `0.682408` (`d4_108`), `0.681036` (`d5_367`), `0.527448` (`d6_1109`), `0.711264` (`d7_3670`), `0.692482` (`d7_3686`).
  - Max single-coordinate 3-coset slab share of non-DC FFT power: `46.12%`, `44.03%`, `46.69%`, `47.38%`, `45.92%`.
  - Heavy-mode (`|x̂|/M > 0.5`) count / `F_7`-rank: `18 / 4`, `20 / 5`, `2 / 1`, `26 / 7`, `16 / 7`.

### Noted Discrepancies Against `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 (On These Exact Five Files)

- On `d6_1109` (`witness_wa_d6_func_1109.txt`), exact slice `max/min = 320/21 = 15.2381` (not `44.875` cited in §6 R3), and `float64` DFT gives `max|x̂|/M = 0.527448` with only `2` modes above `0.5M` (rank `1`), vs. §6 E2's `0.679184` (rank `6/6`).
- On `d4_108`, `d5_367`, and `d7_3670`, `max|x̂|/M` differs slightly from §6 E2 (`0.6824` vs `0.6846`, `0.6810` vs `0.6741`, `0.7113` vs `0.7406`), while `d7_3686` matches to 6 digits (`0.692482`, slab `45.9231%`). This may reflect other staged witness files of the same sizes in `stage22/`.

## Closed-Bucket Check & What Was Killed

- Closest closed buckets: **Bucket 18** (Multi-Mode Bohr-Set Dichotomy), **Bucket 19** (`2^d`-Cube Hole-Counting / Parity Defect), and **Bucket 20** (Optimal-Face Booleanity).
- No upper-bound candidate is proposed and no closed bucket is claimed broken. The verified exact hole fractions `|U|/7^d` rise monotonically from `0.2803` (`d=4`) to `0.4271–0.4296` (`d=7`), consistent with Bucket 19's asymptotic hole-growth obstruction (`1 - (2ϑ/7)^d → 1`).
- **Killed / ruled out for these five records:** non-trivial linear translation symmetry (`|Stab_{F_7^d}(I)| > 1`), empty 1D residue slices (`0` empty slices across all `5` files), and any hidden conflict or duplicate vertex (`0` across all 3 exact methods).
