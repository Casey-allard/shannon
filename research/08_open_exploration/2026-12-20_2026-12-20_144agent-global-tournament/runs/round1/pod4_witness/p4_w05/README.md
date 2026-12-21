# p4_w05 — Flat-Spectrum / Low-Rank-Bohr Probe (`d = 7`)

**Pod:** `pod4_witness`  
**Status:** `numerical` (exact zero-conflict combinatorial verification of independent sets; floating-point 7D FFT spectrum profiles)  
**Candidate:** `false` (structural/witness probe benchmarking `M = 3686, 3670, 3564`; not an upper-bound functional)  
**Closest obstruction buckets:** Buckets **18** (Multi-Mode Bohr-Set Dichotomy), **12** (Low-Order $U^2$ Additive Energy), **17** (Single-Kernel $L^{2q}$ Hölder & Codim-1 Bohr), and **22** (Macroscopic $B_0$-Leakage).

## Summary of Findings

All constructions are **CPU-only** (`CUDA_VISIBLE_DEVICES=""`), pure NumPy, and strictly verified for coordinate range `{0..6}`, `0` duplicates, and `0` conflicts in $C_7^{\boxtimes 7}$ (`N = 7^7 = 823,543`, degree `2,186`). Full exact 7D FFT profiles are stored in [output.json](output.json), [deep_output.json](deep_output.json), and [final_check.json](final_check.json).

### Exact 7D FFT Comparison Table

| Construction / File | `M` | `M^(1/7)` | `func` coords | `max \|x̂\|` | `max_{η≠0} \|x̂\|` | `L4_nondc` | `E_add·7⁷/M⁴` | `B0` share (`(5/7)⁷=9.49%`) | `b1` share | `eff` modes (`/823,542`) | `rk` (`≥0.30 / ≥0.20`) | `chiral_conc` |
|---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| `d7_3670_func` *(staged)* | 3670 | 3.2303 | `[6]` | 0.7113 | — | 12.6871 | 13.687 | 1.75% | 19.67% | 26,406 | `7/7` / `7/7` | 14.93× |
| `d7_3686` *(staged)* | 3686 | 3.2323 | `[]` | 0.6925 | — | 7.3491 | 8.349 | 2.05% | 24.19% | 52,993 | `7/7` / `7/7` | 13.77× |
| `prod_10x367_3670` *(untwisted)* | 3670 | 3.2303 | `[]` | 0.7406 | 0.6810 | 13.1623 | 14.162 | 1.77% | 20.12% | 24,666 | `7/7` / `7/7` | 15.03× |
| `prod_33x108_3564` *(untwisted)* | 3564 | 3.2168 | `[6]` | 0.6867 | 0.6824 | 10.6679 | 11.668 | 1.43% | 17.92% | 31,466 | `7/7` / `7/7` | 16.30× |
| `twist_10x367_trans_3670` | 3670 | 3.2303 | `[]` | 0.7406 | 0.3850 | 5.6220 | 6.622 | 3.29% | 30.49% | 51,254 | `7/7` / `7/7` | 18.26× |
| `twist_10x367_full_3670` ([witness](witness_lowrank_twist_3670.txt)) | 3670 | 3.2303 | `[]` | 0.7406 | **0.1355** | 1.6964 | 2.696 | 3.19% | 30.69% | 243,177 | **`2/2` / `2/2`** | 6.55× |
| `flat_from_twist3670` *(SA, run 1)* | 3670 | 3.2303 | `[]` | 0.6827 | — | **1.3632** | **2.363** | 3.65% | 30.81% | 297,816 | **`2/2` / `2/2`** | 6.17× |
| `deep_flat_twist3670` ([witness](witness_best_flat_3670.txt)) | 3670 | 3.2303 | `[]` | 0.6691 | — | 5.4584 | 6.458 | 2.56% | 26.35% | 129,973 | **`5/5` / `5/5`** | 7.13× |
| `twist_33x108_trans_3564` | 3564 | 3.2168 | `[6]` | 0.6867 | 0.2463 | 3.5966 | 4.597 | 2.79% | 28.43% | 73,827 | `3/3` / `7/7` | 14.76× |
| `twist_33x108_full_3564` ([witness](witness_lowrank_twist_3564.txt)) | 3564 | 3.2168 | `[]` | 0.6867 | **0.0809** | 1.7784 | 2.778 | 2.84% | 28.49% | 321,945 | **`3/3` / `3/3`** | 5.43× |
| `deep_flat_twist3564` ([witness](witness_best_flat_3564.txt)) | 3564 | 3.2168 | `[]` | **0.5898** | — | **1.3739** | **2.374** | 2.96% | 28.53% | **338,166** | **`3/3` / `3/3`** | **5.34×** |
| **`ultra_flat_3686`** ([witness](witness_best_flat_3686.txt)) | **3686** | **3.2323** | `[]` | **0.5267** | — | **3.7825** | **4.783** | 2.62% | 26.82% | **134,435** | `7/7` / `7/7` | 10.55× |
| `scratch_flat_nonproduct` ([witness](witness_scratch_flat.txt)) | 2463 | 3.0514 | `[]` | **0.1237** | — | **0.2808** | **1.281** | 6.15% | 28.81% | **530,061** | `0/0` / `0/0` | 4.80× |
| `rank1_bohr_fullsup_w3` *(control)* | 1911 | 2.9427 | `[]` | 0.7610 | — | 1.1391 | 2.139 | 7.51% | 28.62% | 522,930 | `1/1` / `1/1` | 5.31× |

*(Note: `deep_flat_twist3670` started from `witness_best_flat_3670.txt`, which `script.py` saved from `flat_from_3670_func` since `0.6698 < 0.6827`; `witness_lowrank_twist_3670.txt` preserves the rank-`2/2`, `L4=1.6964` twisted product.)*

## What Is Verified vs. Only Numerical vs. Killed

- **Verified (exact combinatorial check, 0 conflicts, 0 duplicates, coords in `0..6`):**
  1. All 6 saved witnesses (`witness_best_flat_3686.txt`, `witness_best_flat_3670.txt`, `witness_best_flat_3564.txt`, `witness_lowrank_twist_3670.txt`, `witness_lowrank_twist_3564.txt`, `witness_scratch_flat.txt`) pass exact pairwise non-adjacency verification in $C_7^{\boxtimes 7}$ (re-verified from disk in [final_check.json](final_check.json)).
  2. Automorphism-twisted products $\bigcup_{a\in A} \{a\}\times \sigma_a(B)$ ($\sigma_a \in D_{14}^{d_B}\rtimes S_{d_B}$, the exact $C_7^{\boxtimes 7}$ analogue of `c5_nonlinear_keyed_flat_4d`) are independent sets by construction and break the universal `7/7` full-rank heavy-mode pattern of staged records: `witness_lowrank_twist_3670.txt` (`M=3670`, `func=[]`) has heavy-mode GF(7) rank **`2/2`** (both `≥0.30` and `≥0.20`), and `witness_lowrank_twist_3564.txt` (`M=3564`, `func=[]`) has rank **`3/3`**.
- **Numerical (exact 7D FFT to float64 precision; `Parseval` sum verified `< 1e-9`):**
  1. Twisting fibers collapses `max_{η≠0} |x̂|` from `0.6810 → 0.1355` (`5.0×`) at `M=3670` and `0.6824 → 0.0809` (`8.4×`) at `M=3564`, collapsing `E_add·7⁷/M⁴` from `13.687` (`3670_func`) to `2.696` (`2.363` after SA) and raising `B0_share` from `1.75%` to `3.19%` (`3.65%` after SA).
  2. Neutral `1↔1` Fourier-flattening SA **completely shatters** the 2D `A10` peak `[0,0,0,0,0,6,4]` of `d7_3686`, pushing `M=3686` down to `max|x̂| = 0.5267` (`-23.9%`), `L4_nondc = 3.7825` (`-48.5%`), and `eff = 134,435` (`2.54×` higher), with the top 3 modes tied around `0.5266–0.5267` and `B0_share` rising from `2.05% → 2.62%`.
  3. Across all tested moves, flattening `M=3686/3670/3564` monotonically increases both `B0_share` and `b1_share` while reducing `L4_nondc` and `chiral_conc`—yet even at `M=3686`, `B0_share = 2.62%` remains `3.6×` below the random `(5/7)⁷ = 9.49%` baseline.
- **Killed / Negative Results:**
  1. **No `M > 3686` expansion:** Neither twisted seeds (`0` free `0→1` vertices, `0` `(1,2)` expansions across 300 checked vertices per seed) nor `~400,000` iterations of neutral-swap SA yielded any size expansion (`exp = 0` in all runs).
  2. **No truly flat (`max|x̂| ≪ 0.50`) witness at `M ≥ 3564`:** `ultra_flat_3686` plateaued squarely at `max|x̂| = 0.5267` over `13,834` accepted swaps (`28.2s`). By contrast, unbiased non-product `scratch_flat_nonproduct` achieved `max|x̂| = 0.1237` (`L4_nondc = 0.2808`, `B0 = 6.15%`, `eff = 530,061`) at `M = 2463` (`3.0514/dim`). Thus Bucket 18's missing inverse theorem remains open.
  3. **Pure 1D rank-1 Bohr-slice control (`w=3`):** Single-pass greedy inside `|(1,1,1,1,1,1,3)·x mod 7| ≤ 2` reaches only `M = 1911` (`2.9427/dim`, far below `3^7 = 2187`).

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error deep_probe.py
```
