# p4_w04 — Flat-Spectrum & Low-Rank-Bohr Witness Probe on $C_7^{\boxtimes 6}$

**Pod:** `pod4_witness`  
**Status:** `computer-assisted (exact arithmetic)` for exact zero-conflict independence, exact 6D Fourier spectra, and exact $\mathbb{F}_7$-rank verification (no upper-bound candidate submitted; `is_candidate: false`).  
**Closest obstruction buckets:** Bucket 18 (Multi-Mode Bohr-Set Dichotomy), Bucket 12 (Low-Order $U^2$ Additive Energy), Bucket 17 (Codim-1 Bohr $\vartheta_{\text{bias}}$).

## Verified Summary Table (`script.py` -> `output.json`)

Every set below passed exact pairwise verification (`0` duplicates, `0` conflicts under Lee distance $\le 1 \pmod 7$ across all pairs). `rkALL` is the exact $\mathbb{F}_7$-rank over **all** nonzero Fourier modes with $|\hat{x}(\chi)| > 10^{-10}$ (not just heavy modes). `x/rnd` compares $\max_{\chi \ne 0}|\hat{x}(\chi)|$ against $\sqrt{\ln((7^6-1)/2)/M}$, and `Q4` compares $L^4_{\text{non-DC}} = \sum_{\chi \ne 0}|\hat{x}(\chi)|^4$ against the random baseline $2(7^6-1)/M^2$.

| Label | $M$ | $M^{1/6}$ | $\max\|\hat{x}\|$ | `x/rnd` | $L^4_{\text{non-DC}}$ | `Q4` | `rkALL` | $b_0$ | $b_1$ | `max3` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `bench_d6_1109` | 1109 | 3.21728 | 0.5274 | 5.30x | 1.9054 | 9.96x | 6 | 0.0444 | 0.3866 | 0.7529 |
| `bench_367x3_1101` | 1101 | 3.21340 | 0.7490 | 7.50x | 9.0973 | 46.87x | 6 | 0.0331 | 0.3124 | 1.0000 |
| `bench_108x10_1080` | 1080 | 3.20310 | 0.7115 | 7.06x | 9.0915 | 45.07x | 6 | 0.0220 | 0.2442 | 0.9000 |
| `lowrank_r3_M1029` | 1029 | 3.17738 | 1.0000 | 9.68x | 79.4568 | 357.56x | **3** | 0.0672 | 0.3327 | 1.0000 |
| `lowrank_r4_M1078` | 1078 | 3.20211 | 0.8818 | 8.74x | 19.6014 | 96.81x | **4** | 0.0493 | 0.4378 | 1.0000 |
| `lowrank_r5_M1050` | 1050 | 3.18810 | 0.7206 | 7.05x | 9.7767 | 45.81x | **5** | 0.0183 | 0.2230 | 0.8667 |
| `flat_best_low_max` | 980 | 3.15165 | **0.1018** | **0.96x** | **0.2639** | **1.08x** | 6 | 0.0564 | 0.3727 | **0.4918** |
| `w_flat_rand_w100_977` | 977 | 3.15004 | 0.1073 | 1.01x | 0.2642 | 1.07x | 6 | 0.0571 | 0.3744 | 0.5036 |
| `w_flat_rand_w0_978` | 978 | 3.15057 | 0.2066 | 1.95x | 0.2767 | 1.12x | 6 | 0.0557 | 0.3729 | 0.5511 |
| `w_flat_kick550_1053` | 1053 | 3.18961 | 0.4141 | 4.06x | 1.3891 | 6.55x | 6 | 0.0517 | 0.3824 | 0.6809 |
| `w_flat_kick650_1090` | 1090 | 3.20803 | 0.4429 | 4.41x | 1.8023 | 9.10x | 6 | 0.0482 | 0.3857 | 0.6936 |
| `w_flat_kick750_1098` | 1098 | 3.21194 | 0.4765 | 4.76x | 1.8601 | 9.53x | 6 | 0.0461 | 0.3882 | 0.7158 |

## What Is Proved / Verified vs. Numerical / Killed

- **Verified (exact arithmetic / computer-assisted):**
  1. All 9 newly constructed witnesses (`M` from `977` to `1098`) are exact independent sets in $C_7^{\boxtimes 6}$ (`0` conflicts, `0` duplicates).
  2. **Exact reduced $\mathbb{F}_7$-rank exists above $M = 1000$:** using coset unions $I = S + K$ of independent linear subspaces $K \subset \mathbb{F}_7^6$:
     - `rank = 3` (`w_d6_1029_r3.txt`): $K$ has $\dim = 3$, $|K| = 343$, $|S| = 3$, $M = 1029$ (all nonzero modes lie in $K^\perp$ of dimension 3; $|S|=3$ is proved optimal for every $\dim(K)=3$ since $4 \times 343 = 1372 > \vartheta(C_7)^6 \approx 1331.3$).
     - `rank = 4` (`w_d6_1078_r4.txt`): $K = \mathrm{span}((0,2,3,2,0,5), (2,6,2,3,3,5))$, $|K| = 49$, $|S| = 22$, $M = 1078$ (99.81% of $108 \times 10 = 1080$, 98.99% of $33^2 = 1089$, 97.20% of $1109$). Five additional distinct 2D subspaces also achieved $M = 1078$ in a 678-subspace scan.
     - `rank = 5` (`w_d6_q1_1112.txt`): $K = \mathrm{span}((1,1,1,2,0,0))$, $|K| = 7$, $|S| = 150$, $M = 1050$ (built via $I_4(105) \times I_2(10)$ where $I_4(105)$ is a 1D-quotient code of $C_7^{\boxtimes 4}$).
  3. **Quasi-random flat-spectrum witness at $M = 980$:** `witness_flat_best_max.txt` achieves $M^{1/6} = 3.15165$ with $\max_{\chi \ne 0}|\hat{x}(\chi)| = 0.1018$ (`0.96x` IID random noise floor), $L^4_{\text{non-DC}} = 0.2639$ (`1.08x` random), and 3-consecutive-coset concentration `0.4918` (vs `0.7529` on `d6_1109` and `1.0000` on `lowrank_r3`/`lowrank_r4`). Notably, its $b_1$ Parseval energy share remains `0.3727` (nearly identical to `d6_1109`'s `0.3866`).
  4. **Flattened above $33^2 = 1089$:** `w_flat_kick650_1090.txt` ($M=1090, \max|\hat{x}|=0.4429$) and `w_flat_kick750_1098.txt` ($M=1098, \max|\hat{x}|=0.4765$) both strictly exceed `1089` and `1080` while lowering $\max|\hat{x}|$ below `d6_1109`'s `0.5274`.
- **Negative search observations (not impossibility proofs):**
  - No `M >= 1110` witness was found.
  - No `dim(K)=2` quotient achieved $|S| \ge 23$ ($M = 1127$) across 678 random/structured 2D subspaces (`0/678`).
  - No `dim(K)=1` blind search beat `M = 861`, and seeded ILS on `v=[1,1,1,2,0,0]` stayed at `M = 1050` (though `d=5` `v=[1,1,1,2,0]` climbed from `315` to `329 = 7*47`).
  - Random-born `search_flat_v2` `grow` runs plateaued at `M = 980` (`max = 0.1018`); kicking `d6_1109` to 550–750 vertices bridged into `M = 1053..1098` with `max = 0.414..0.477` (still Bohr-peaked).
- **What was killed:** No new upper-bound mechanism was proposed. As a structural diagnostic on Bucket 18, both "all large ($M>1000$) independent sets require full $\mathbb{F}_7$-rank $d/d$" and "no nearly-flat ($\max|\hat{x}| \approx 0.10$) independent set exists near $3.15^d$" are explicitly refuted at $d=6$.

## Files & Reproduction

- `script.py`: exact verifier + 6D FFT + exact $\mathbb{F}_7$-rank audit (produces `output.json`).
- `search_quot.c`, `search_quot_v2.c`: Cayley quotient $C_7^d / K$ SA and ILS solvers (compiled binaries deleted).
- `search_flat.c`, `search_flat_v2.c`: active-set 6D radix-7 FFT flattening & `subrank` SA solvers (compiled binaries deleted).
- Witness coordinate files (`0..6`, 6 ints per line): `w_d6_1029_r3.txt`, `w_d6_1078_r4.txt`, `w_d6_q1_1112.txt`, `witness_flat_best_max.txt`, `w_flat_rand_w0_978.txt`, `w_flat_rand_w100_977.txt`, `w_flat_kick550_1053.txt`, `w_flat_kick650_1090.txt`, `w_flat_kick750_1098.txt`.

Reproduce verification:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
