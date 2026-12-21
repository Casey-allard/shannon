# r2_p4_w04 — `d = 7` Record Push `> 3,686` (Bohr-Biased Constructive + Backfill + Tabu)

**Pod:** `pod4_witness`  
**Status:** `numerical` (all 19 saved independent-set witnesses are **exact** under two independent combinatorial verifiers; 7D FFT spectra are float64 with Parseval error `<= 5.68e-14`)  
**Candidate:** `false` (finite lower-bound witnesses in `C_7^{boxtimes 7}`; not an upper-bound functional)  
**Closest obstruction buckets:** Buckets **18** (Multi-Mode Bohr-Set Dichotomy), **17** (Single-Kernel `L^{2q}` Hölder & Codim-1 Bohr), **12** (Low-Order `U^2` Additive Energy), and **22** (Macroscopic `B_0`-Leakage).

## Outcome Summary

- **Did we break `M >= 3,687`?** **No** (`best_M = 3,686`, `beat_3686 = false`). Across `solver2` (`472` restarts) and `solver3` (`39` restarts), infeasible fixed-size `M = 3,687` min-conflict tabu (with exact `c_0`/`c_1`/`c_2` reservoirs) repeatedly reached `min_edges = 1` (unique conflicting pair) but never `0`.
- **Did we find structurally new `M >= 3,650` witnesses (and reach `M = 3,666` purely from scratch)?** **Yes** — **9** saved witnesses satisfy `M >= 3,650` and `isect_3686 <= M - 60`, including **4 genuinely distinct, maximal, non-Toeplitz `M = 3,686` witnesses** spreading `367`-size `(x_5, x_6)` fibers across up to **`43/49`** distinct 2D cells, and **`M = 3,666` from pure 19-mode Bohr-biased constructive greedy + backfill + tabu (zero coordinates seeded)**.
- **Non-Toeplitz verification:** Every single one of the **19/19** saved witnesses has `stabilizer_order = 1`, `affine_gf7_rank = 7` (not contained in any single coset `w·x ≡ c mod 7`), and `uncovered = 0` (maximal in `Z_7^7`, `N = 823,543`).

## Key Verified Witnesses (`19/19` PASS Method A + Method B)

Independent verifier: [script.py](script.py) (Method A: exact Python big-int coordinate bitmasks; Method B: exact chunked vectorized NumPy all-pairs Lee distance). Full metrics: [output.json](output.json).

| Witness File | `M` | `M^(1/7)` | Origin | `isect_3686` | `x56` fibers (`/49`) | `max \|x̂\|/M` | `L4_nondc` | `B0` (`c34`) | `b1` (`c34`) | `rk50` / `stab` / `aff` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| [witness_p2_t4_r6_M3686.txt](witnesses/witness_p2_t4_r6_M3686.txt) | **3686** | `3.232272` | LNS+backfill+tabu | `3215` (`-471`) | **43** (`max 357`) | **0.6441** | **5.9166** | `0.025238` | `0.251568` | `7 / 1 / 7` |
| [witness_p2_t5_r9_M3686.txt](witnesses/witness_p2_t5_r9_M3686.txt) | **3686** | `3.232272` | LNS+backfill+tabu | `3279` (`-407`) | **35** (`max 361`) | `0.6623` | `6.3312` | `0.025083` | `0.249324` | `7 / 1 / 7` |
| [witness_p2_t5_r3_M3686.txt](witnesses/witness_p2_t5_r3_M3686.txt) | **3686** | `3.232272` | LNS+backfill+tabu | `3341` (`-345`) | **33** (`max 364`) | `0.6719` | `6.5439` | `0.024652` | `0.247809` | `7 / 1 / 7` |
| [witness_p2_t1_r12_M3686.txt](witnesses/witness_p2_t1_r12_M3686.txt) | **3686** | `3.232272` | LNS+backfill+tabu | `3606` (`-80`) | `23` (`max 367`) | `0.6953` | `7.2554` | `0.021823` | `0.243536` | `7 / 1 / 7` |
| [witness_BEST_M3686.txt](witnesses/witness_BEST_M3686.txt) | **3686** | `3.232272` | staged `d7_3686` ref | `3686` | `21` (`max 367`) | `0.6925` | `7.3491` | `0.020461` | `0.241865` | `7 / 1 / 7` |
| [witness_p2_div_t6_M3684.txt](witnesses/witness_p2_div_t6_M3684.txt) | **3684** | `3.232021` | diversity ruin+tabu | `3310` (`-376`) | `23` (`max 367`) | `0.7430` | `7.4923` | `0.022721` | `0.247926` | `7 / 1 / 7` |
| [witness_p2_t3_r10_M3670.txt](witnesses/witness_p2_t3_r10_M3670.txt) | **3670** | `3.230264` | from `d7_3670` | `10` (`i3670=3667`) | `49` (`max 108`) | `0.7111` | `12.6780` | `0.017562` | `0.196828` | `7 / 1 / 7` |
| [witness_pure40_BEST_M3666.txt](witnesses/witness_pure40_BEST_M3666.txt) | **3666** | `3.229761` | **pure 19-mode Bohr** | `2841` (`-825`) | `12` (`max 367`) | `0.7131` | `12.7631` | `0.019591` | `0.202262` | `7 / 1 / 7` |
| [witness_pure40_BEST_M3659.txt](witnesses/witness_pure40_BEST_M3659.txt) | **3659** | `3.228879` | **pure 19-mode Bohr** | `2730` (`-929`) | `13` (`max 367`) | `0.7119` | `12.7192` | `0.019788` | `0.203091` | `7 / 1 / 7` |
| [witness_pure40_BEST_M3651.txt](witnesses/witness_pure40_BEST_M3651.txt) | **3651** | `3.227870` | **pure 19-mode Bohr** | `2758` (`-893`) | `12` (`max 367`) | `0.7125` | `12.8131` | `0.020312` | `0.204796` | `7 / 1 / 7` |
| [witness_s3_pure_M3635_i2841.txt](witnesses/witness_s3_pure_M3635_i2841.txt) | **3635** | `3.225845` | pure 48-mode Bohr | `2841` | — | `0.7249` | `13.1076` | — | — | `7 / 1 / 7` |
| [witness_p1_family4_M3540.txt](witnesses/witness_p1_family4_M3540.txt) | **3540** | `3.213664` | pure 19-mode (Run 1) | `2167` | `12` | `0.7712` | `14.2660` | `0.026177` | `0.223531` | `7 / 1 / 7` |
| [witness_p1_family0_M3005.txt](witnesses/witness_p1_family0_M3005.txt) | **3005** | `3.139315` | random `2+5` Bohr | `31` | `13` | `0.7205` | `15.3352` | `0.030406` | `0.211988` | `7 / 1 / 7` |
| [witness_p1_family1_M2617.txt](witnesses/witness_p1_family1_M2617.txt) | **2617** | `3.077922` | 7D cyclic Bohr | `18` | `49` | `0.6417` | `6.0455` | `0.064444` | `0.294063` | `7 / 1 / 7` |
| [witness_p1_family2_M2609.txt](witnesses/witness_p1_family2_M2609.txt) | **2609** | `3.076577` | random sparse Bohr | `17` | `49` | `0.6873` | `1.5203` | `0.053391` | `0.282691` | `2 / 1 / 7` |
| [witness_p1_family3_M2602.txt](witnesses/witness_p1_family3_M2602.txt) | **2602** | `3.075396` | random `3+4` Bohr | `7` | `49` | `0.5954` | `0.9779` | `0.053106` | `0.279280` | `1 / 1 / 7` |

## Separated Claims

- **Exact / Verified (combinatorial):** All 19 saved witnesses pass both Method A (big-int bitmasks) and Method B (chunked NumPy all-pairs Lee distance) with `0` duplicates, `0` conflicts, `uncovered = 0`, `stabilizer_order = 1`, and `affine_gf7_rank = 7`.
- **Numerical (7D FFT):** Parseval error `<= 5.68e-14` across all 19 witnesses. Moving `d7_3686` along the `M = 3,686` plateau (`witness_p2_t4_r6_M3686.txt`, `471` vertices swapped) drops `max|x̂|/M` from `0.6925 → 0.6441`, drops `L4_nondc` from `7.3491 → 5.9166` (`-19.5%`), and disperses `(x_5, x_6)` occupancy from `21/49 → 43/49` cells with zero intact `I_367` fibers remaining.
- **Pure-Bohr Mode-Count Tradeoff:** From zero seeded coordinates, **48** empirical Fourier modes yielded a much stronger raw greedy pass (`M = 3,519`, `95.5%` of `3,686`, vs. `3,105–3,332` for **19** modes), yet **19** modes climbed higher after backfill + tabu (`M = 3,666` vs. `3,635`, `+31`), showing excessive Bohr constraints over-lock the initial greedy basin.
- **Negative / Killed:** No `M >= 3,687` witness was found in ~300s of 8-core C++20 search across 3 solvers (`solver.cpp`, `solver2.cpp`, `solver3.cpp`), including `511` infeasible `M = 3,687` min-conflict tabu restarts (`min_edges = 1`) and `2→3` ejection scans. Unseeded generic (non-`3686`-mode) Bohr families capped at `M = 3,005` (`2+5`), `2,617` (7D cyclic), `2,609` (random sparse), and `2,602` (`3+4`).

## Reproduction

```bash
# Re-verify all 19 saved witnesses and regenerate output.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```

C++20 solver sources preserved (compiled binaries deleted per workspace hygiene): `solver.cpp` (`run1.log`), `solver2.cpp` (`run2.log`), `solver3.cpp` (`run3.log`, `modes_3686_top48.txt`).
