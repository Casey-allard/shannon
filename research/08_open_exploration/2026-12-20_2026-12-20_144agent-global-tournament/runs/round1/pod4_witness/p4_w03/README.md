# p4_w03 — Anti-Bohr / Low-$E_{\text{add}}$ Code Synthesis ($d=4, 5$)

**Pod:** `pod4_witness`  
**Status:** `numerical` (exact integer zero-conflict verification, exact integer $E_{\text{add}}$ and $C_3$, floating-point FFT norms and KKT lower bounds)  
**Closest Buckets:** **12** (Low-Order $U^2$ Additive Energy), **18** (Multi-Mode Bohr-Set Dichotomy), **21** (Pure $g$-Parseval Water-Filling)  
**Candidate / Gate:** Not a Species 1 or Species 2 upper-bound candidate (`is_candidate: false`, `gate_passed: false`).

## Summary of Exact Results

Using feasibility-first conflict-repair SA, incremental $E_{\text{add}}$-minimizing 1-swap SA, ruin-and-recreate (`drop k` + refill), and direct $\ell_\infty$-Fourier (`max|xhat|`) polishing in pure Python/NumPy (`script.py`, `187.66s`), we constructed and independently verified **26 exact conflict-free independent sets** in $C_7^{\boxtimes 4}$ and $C_7^{\boxtimes 5}$ (all saved under `witnesses/` and checked for zero duplicates, zero conflicts, $\sum_\chi |\hat{x}|^2 g(\chi) = 7^d/M$ to $< 10^{-10}$, and exact $E_{\text{add}}$ vs. Parseval FFT to $< 10^{-6}$).

Calibration check on $C_7^1$ ($I = \{0,2,4\}$): exact $E_{\text{add}} = 19$ ($E_{\text{add}}/|I|^3 = 19/27 = 0.703704$), exact Gowers cube count $C_3 = 33$ ($U^3/|I|^4 = 33/81 = 0.407407$), matching Bucket 12 of `MASTER_OBSTRUCTION_MAP_2026-12-20.md`.

### $d = 4$ ($N = 2{,}401$; staged record `M=108`, $\rho = 3.223710$)

| Witness | $M$ | $\rho = M^{1/4}$ | $E_{\text{add}}/M^3$ | $\times E_{\text{rand}}$ | $\times$ KKT LB | $U^3/M^4$ | $L_4^{\text{non-DC}}$ | $\max_{\chi\ne 0}|\hat{x}|$ | 3-coset | $b=1$ share | heavy $b=1$ $\mathbb{F}_7$-rk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_M85_low_eadd` | 85 | 3.03637 | 0.05404 | 0.945 | 1.129 | 0.001496 | 0.526 | 0.2394 | 0.612 | 0.541 | 0 |
| `d4_M95_low_eadd` | 95 | 3.12199 | **0.05745** | **0.976** | **1.124** | **0.001487** | **0.452** | **0.2172** | **0.547** | 0.579 | **0** |
| `d4_M98_low_eadd` | 98 | 3.14635 | 0.05943 | 0.999 | 1.140 | 0.001513 | 0.456 | 0.2397 | 0.602 | 0.590 | 0 |
| `d4_M100_low_eadd` | 100 | 3.16228 | 0.06044 | 1.008 | 1.144 | 0.001521 | 0.451 | 0.2584 | 0.570 | 0.601 | 0 |
| `d4_M100_min_xhat` | 100 | 3.16228 | 0.06226 | 1.039 | — | 0.001577 | 0.495 | **0.2379** | 0.580 | — | 0 |
| `d4_M101_low_eadd` | 101 | 3.17018 | 0.06121 | 1.017 | 1.151 | 0.001532 | 0.455 | 0.2633 | 0.594 | 0.597 | 0 |
| `d4_M102_low_eadd` | 102 | 3.17800 | **0.06265** | **1.038** | **1.170** | **0.001564** | **0.475** | **0.2801** | 0.608 | 0.609 | **0** |
| `d4_M102_min_xhat` | 102 | 3.17800 | 0.06462 | 1.070 | — | 0.001629 | 0.521 | **0.2505** | 0.618 | — | 0 |
| `d4_M104_low_eadd` | 104 | 3.19344 | 0.12908 | 2.121 | 2.379 | 0.005028 | 1.980 | 0.6249 | 0.856 | 0.628 | 4 |
| `d4_M105_low_eadd` | 105 | 3.20109 | 0.12368 | 2.025 | 2.265 | 0.004407 | 1.828 | 0.6636 | 0.867 | 0.621 | 4 |
| `d4_M106_low_eadd` | 106 | 3.20868 | 0.13697 | 2.234 | 2.492 | 0.005804 | 2.103 | 0.6756 | 0.849 | 0.626 | 4 |
| `d4_M108_low_eadd` | 108 | 3.22371 | 0.20259 | 3.278 | 3.637 | 0.014831 | 3.504 | 0.6837 | 0.870 | 0.637 | 4 |
| **Staged record (`M=108`)** | 108 | 3.22371 | 0.20405 | 3.302 | 3.663 | 0.014826 | 3.536 | 0.6824 | 0.870 | 0.637 | 4 |

Monte Carlo uniform random $M$-subset baselines ($40$ trials each):
- `M=95`: `E_rand/M^3=0.05876`, `U^3_rand/M^4=0.001530`, `max|xhat|_rand=0.2772`
- `M=100`: `E_rand/M^3=0.05985`, `U^3_rand/M^4=0.001503`, `max|xhat|_rand=0.2645`
- `M=102`: `E_rand/M^3=0.06038`, `U^3_rand/M^4=0.001495`, `max|xhat|_rand=0.2612`

### $d = 5$ ($N = 16{,}807$; staged record `M=367`, $\rho = 3.257866$)

| Witness | $M$ | $\rho = M^{1/5}$ | $E_{\text{add}}/M^3$ | $\times E_{\text{rand}}$ | $\times$ KKT LB | $U^3/M^4$ | $L_4^{\text{non-DC}}$ | $\max_{\chi\ne 0}|\hat{x}|$ | 3-coset | $b=1$ share | heavy $b=1$ $\mathbb{F}_7$-rk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d5_M280_low_eadd` | 280 | 3.08625 | 0.02312 | 0.982 | 1.131 | 0.000210 | 0.388 | **0.1628** | 0.554 | 0.463 | 0 |
| `d5_M300_low_eadd` | 300 | 3.12913 | **0.02420** | **0.997** | **1.130** | **0.000209** | 0.356 | 0.1841 | 0.560 | 0.473 | **0** |
| `d5_M300_min_xhat` | 300 | 3.12913 | 0.02455 | 1.011 | — | 0.000212 | 0.375 | **0.1711** | **0.530** | — | 0 |
| `d5_M310_low_eadd` | 310 | 3.14970 | 0.02500 | 1.014 | 1.140 | 0.000211 | **0.355** | 0.2184 | 0.571 | 0.469 | 0 |
| `d5_M320_low_eadd` | 320 | 3.16979 | **0.02626** | **1.048** | **1.170** | **0.000217** | 0.379 | **0.3144** | 0.634 | 0.474 | **0** |
| `d5_M330_low_eadd` | 330 | 3.18936 | 0.03842 | 1.509 | 1.673 | 0.000354 | 0.957 | 0.4777 | 0.739 | 0.495 | 4 |
| `d5_M343_low_eadd` | 343 | 3.21410 | 0.07077 | 2.723 | 2.992 | 0.000994 | 2.468 | 0.6360 | 0.860 | 0.514 | 5 |
| `d5_M350_low_eadd` | 350 | 3.22711 | 0.08483 | 3.226 | 3.531 | 0.001482 | 3.073 | 0.6223 | 0.863 | 0.517 | 5 |
| `d5_M360_low_eadd` | 360 | 3.24534 | 0.11503 | 4.303 | 4.684 | 0.003001 | 4.371 | 0.6771 | 0.864 | 0.526 | 5 |
| `d5_M367_low_eadd` | 367 | 3.25787 | 0.13428 | 4.965 | 5.384 | 0.004789 | 5.149 | 0.6810 | 0.864 | 0.533 | 5 |
| **Staged record (`M=367`)** | 367 | 3.25787 | 0.13428 | 4.965 | 5.384 | 0.004789 | 5.149 | 0.6810 | 0.864 | 0.533 | 5 |

Monte Carlo uniform random $M$-subset baselines ($15$ trials each):
- `M=280`: `E_rand/M^3=0.02359`, `U^3_rand/M^4=0.000215`, `max|xhat|_rand=0.1875`
- `M=300`: `E_rand/M^3=0.02425`, `U^3_rand/M^4=0.000209`, `max|xhat|_rand=0.1799`
- `M=320`: `E_rand/M^3=0.02507`, `U^3_rand/M^4=0.000206`, `max|xhat|_rand=0.1750`

### Algebraic Quadratic Seeds (Non-SA Baseline)
- `alg_quad_d4_M85`: $M=85$ ($\rho=3.03637$), $E/M^3=0.06071$ ($1.062\times$ random), $U^3/M^4=0.001741$, $\max|\hat{x}|=0.3146$, rank $= 0$.
- `alg_quad_d5_M246`: $M=246$ ($\rho=3.00737$), $E/M^3=0.02316$ ($1.029\times$ random), $U^3/M^4=0.000233$, $\max|\hat{x}|=0.2110$, rank $= 0$.

## Key Takeaways & Honest Limits

1. **What is exact / verified:** All 26 saved vertex sets under `witnesses/` were independently re-verified to have zero duplicates, zero conflicts in $C_7^{\boxtimes d}$, exact integer $E_{\text{add}}$ matching Parseval FFT (`< 1e-6`), exact integer Gowers cube count $C_3$, and $\sum_\chi |\hat{x}|^2 g(\chi) = 7^d/M$ (`< 1e-10`).
2. **Prior anti-Bohr benchmark beaten:** At $d=4, M=95$ ($\rho=3.1220$), `d4_M95_low_eadd` improves on the prior `exp113` benchmark ($\max|\hat{x}|=0.2987, L_4=0.6389$) to $\max|\hat{x}|=0.2172$ (`-27.3%`), $L_4=0.452$ (`-29.3%`), $E_{\text{add}}/M^3=0.05745$ (`0.976x` random), and $U^3/M^4=0.001487$ (`0.972x` random, `10.0x` below the staged `M=108` record).
3. **Matched $\rho_c \approx 3.17$–$3.18$ empirical crossover (NOT a proved threshold):** Both $d=4$ and $d=5$ stay strictly flat (`heavy b=1 rank = 0`, `E/M^3 <= 1.05x` random, `1.12x–1.17x` KKT floor, `3-coset share <= 0.634`) up through $M=102$ ($\rho=3.1780$) and $M=320$ ($\rho=3.1698$), and snap to rank $4$–$5$ Bohr structure at $M\ge 104$ and $M\ge 330$ **under our sampler**. Because $M\ge 104$ and $M\ge 330$ were seeded from subsampled staged records (and `d4_M105` even achieved lower $E_{\text{add}}/M^3$ than `d4_M104`), this crossover is an **empirical sampling/rigidity boundary**, NOT a proof that flat codes cannot exist above $\rho=3.18$.
4. **Notice $b=1$ $\ell_2$ mass is nearly invariant:** Even ultra-flat anti-Bohr codes carry `54–61%` ($d=4$) and `46–48%` ($d=5$) of their non-DC Parseval mass in the $b=1$ shell (compared to `63.7%` and `53.3%` for the staged records) because $g(\chi) < 0$ drives independence there. What explodes in Bohr records is **concentration** ($\max|\hat{x}|$, $L_4$, $U^3$, 3-coset share, and heavy $b=1$ $\mathbb{F}_7$-rank), not $b=1$ $\ell_2$ share.
5. **What was NOT proved / what failed:** We did not construct flat codes at record size ($d=4, M=108$ stayed at $E/M^3=0.20259$, $d=5, M=367$ stayed unchanged at $0.13428$ under 1-swap + small-$k$ ruin-and-recreate SA), and we did not prove an inverse theorem ruling out flat-spectrum independent sets at $(\vartheta(C_7)-\varepsilon)^d$.
