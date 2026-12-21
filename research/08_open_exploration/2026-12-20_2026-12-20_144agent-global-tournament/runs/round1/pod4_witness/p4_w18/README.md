# `p4_w18` — Asymmetric / Chiral / Aperiodic / Achiral Counterexamples in `C_7^{boxtimes 4..6}`

**Status:** `computer-assisted (exact arithmetic)` for independence, `Aut(C_7^{boxtimes d}) = D_14^d rtimes S_d` stabilizers, and `AGL(d, F_7)` trivial-stabilizer proofs; `numerical` (float64 FFT cross-correlations rounded to integers) for full `B_d` near-symmetry overlaps, Fourier ratios, and additive energy.  
**Is candidate?** `false` (finite counterexamples breaking symmetry, periodicity, Bohr-peak, and chirality assumptions; NOT an upper bound on `Theta(C_7)` and NOT a Species 1 or Species 2 gate candidate).  
**Closest Obstruction Map buckets:** **Bucket 12** (low-order additive energy), **Bucket 18** (multi-mode Bohr-set dichotomy), and **§6 E2, R1–R3** (heavy-mode / Bohr / 1D-slice structural claims). Outside auto-rejected families 1–5.

## Exact Methodology

Run with:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Runtime: `61.41s`. Writes all witness JSON files under `witnesses/` and full machine-readable results in [`output.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w18/output.json).

- **Independence (`exact`):** Pure-integer check over all `M(M-1)/2` vertex pairs that `max_j d_7(u_j, v_j) >= 2` and no duplicates exist (`0` conflicts across all 16 objects).
- **`Aut(C_7^{boxtimes d}) = D_14^d rtimes S_d` stabilizer (`exact`):** 1D cyclic-histogram shift filtering + centroid pinning (`7 nmid M`) + exact integer set-equality verification.
- **`AGL(d, F_7)` trivial-stabilizer proof (`exact`):** When `7 nmid M`, shift `I` to centroid-zero `I_0 = I - c` (so any `g(x)=Ax+b` fixing `I_0` has `b=0`). Compute pure-integer `GL(d, F_7)`-invariant vertex colors (`x==0`, `k*x in I_0` for `k=2..6`, exact counts of `x+y`, `x-y`, `2x-y`, `3x-y in I_0`). In all 11 chiral sets (3 baselines + 8 Family A), singleton color classes at round 0 already have exact `F_7`-rank `d`, proving `Stab_{AGL(d, F_7)}(I) = {id}` (and hence `Stab_{Aut(C_7^{boxtimes d})}(I) = {id}` and strict chirality).
- **Near-symmetry & chirality defects (`FFT rounded to int`):**
  - `max_t = max_{t != 0} |I cap (I+t)| / M` (partial translation periodicity).
  - `max_i = max_t |I cap (-I+t)| / M` (central inversion overlap).
  - `even = max_{g in B_d, det=+1, g!=id} max_t |I cap g_t(I)| / M`.
  - `odd = max_{g in B_d, det=-1} max_t |I cap g_t(I)| / M`; **chirality defect** `Ch_det = 1 - odd`.
  - **Exhaustive** over all `384` `B_4` cosets (`921,984` group elements) at `d=4` and all `3,840` `B_5` cosets (`64,538,880` group elements) at `d=5`; **structured non-exhaustive** cosets (all 64 sign flips, all 15 transpositions with edge-signs, cyclic shifts, reversals) at `d=6`.
- **Canonical Fourier `B_b` shells:** Uses `b = #{j : min(chi_j, 7 - chi_j) == 3}` matching Obstruction Map §6 E2 (`baseline_d4_108` gives `b=1: 0.6372`, `b=1..3: 0.9251`).

## Results Summary (`16/16` Zero-Conflict)

| Name | `d` | `M` | `\|Aut\|` | `AGL=1` | `max_t` | `max_i` | `max_f` | `E/M³` | `even` | `odd` | `Ch_det` | `b=1` | `b=1..3` | `>=.5M` | `>=.3M` | `empty 1D` |
|---|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `baseline_d4_108` | 4 | 108 | 1 | ✓ | 0.5741 | 0.7778 | 0.6824 | 0.2041 | 0.7778 | 0.2778 | 0.7222 | 0.6372 | 0.9251 | 18 | 44 | 0 |
| `baseline_d5_367` | 5 | 367 | 1 | ✓ | 0.5640 | 0.6104 | 0.6810 | 0.1343 | 0.7003 | 0.6839 | 0.3161 | 0.5327 | 0.9150 | 20 | 92 | 0 |
| `baseline_d6_1109` | 6 | 1109 | 1 | ✓ | 0.2940 | 0.5392 | 0.5274 | 0.0274 | 0.5392 | 0.6348 | 0.3652 | 0.3866 | 0.8905 | 2 | 42 | 0 |
| `d4_aperiodic_chiral_100` | 4 | 100 | 1 | ✓ | **0.1600** | **0.1600** | **0.3620** | **0.0662** | **0.2100** | **0.2500** | **0.7500** | 0.5984 | 0.9126 | **0** | 8 | 0 |
| `d4_aperiodic_chiral_104` | 4 | 104 | 1 | ✓ | 0.2788 | 0.2788 | 0.5661 | 0.0912 | 0.2885 | 0.3077 | 0.6923 | 0.6233 | 0.9279 | 4 | 20 | 0 |
| `d4_from_scratch_flat` | 4 | 89 | 1 | ✓ | **0.0899** | **0.1348** | **0.3055** | **0.0572** | **0.2135** | **0.2472** | **0.7528** | 0.5519 | 0.8697 | **0** | 2 | 0 |
| `d5_aperiodic_chiral_317` | 5 | 317 | 1 | ✓ | **0.1861** | **0.1893** | 0.4798 | **0.0372** | **0.2177** | **0.2145** | **0.7855** | 0.4910 | 0.8988 | **0** | 12 | 0 |
| `d5_aperiodic_chiral_340` | 5 | 340 | 1 | ✓ | 0.3794 | 0.3529 | 0.6378 | 0.0745 | 0.4853 | 0.4265 | 0.5735 | 0.5159 | 0.9109 | 10 | 66 | 0 |
| `d5_from_scratch_flat` | 5 | 262 | 1 | ✓ | **0.0458** | **0.0611** | **0.1765** | **0.0229** | **0.0992** | **0.2176** | **0.7824** | 0.4627 | 0.8754 | **0** | **0** | 0 |
| `d6_aperiodic_chiral_950` | 6 | 950 | 1 | ✓ | **0.0916** | **0.1095** | 0.4220 | **0.0140** | **0.1095** | **0.3042** | **0.6958** | 0.3805 | 0.8760 | **0** | 12 | 0 |
| `d6_aperiodic_chiral_1020` | 6 | 1020 | 1 | ✓ | 0.1500 | 0.2373 | 0.4158 | 0.0179 | 0.2373 | 0.4235 | 0.5765 | 0.3840 | 0.8809 | **0** | 22 | 0 |
| `d4_achiral_tau01` | 4 | 96 | 2 | ✗ | 0.3125 | 0.3958 | 0.5473 | 0.0819 | 0.3958 | **1.0000** | 0.0000 | 0.5444 | 0.9048 | 2 | 22 | 0 |
| `d5_achiral_tau01` | 5 | 290 | 2 | ✗ | 0.2517 | 0.1379 | 0.5394 | 0.0290 | 0.2552 | **1.0000** | 0.0000 | 0.4412 | 0.8917 | 2 | 2 | 0 |
| `d6_achiral_tau01` | 6 | 842 | 2 | ✗ | 0.2494 | 0.0570 | 0.5656 | 0.0120 | 0.2708 | **1.0000** | 0.0000 | 0.3521 | 0.8632 | 2 | 6 | 0 |
| `d5_mirror_324` | 5 | 324 | 2 | ✗ | 0.6667 | 0.7778 | 0.7490 | 0.1436 | 0.7778 | **1.0000** | 0.0000 | 0.3781 | 0.9366 | 28 | 106 | 4 |
| `d6_mirror_1101` | 6 | 1101 | 2 | ✗ | 0.6667 | 0.6104 | 0.7490 | 0.0945 | 0.6104 | **1.0000** | 0.0000 | 0.3124 | 0.9037 | 30 | 218 | 4 |

## Key Findings (What Is Proved vs Numerical vs Open)

1. **Proved (`exact arithmetic`):**
   - All 13 newly constructed witnesses (`witnesses/*.json`) and 3 staged baselines are exact `0`-conflict independent sets.
   - All 8 Family A sets have `Stab_{AGL(d, F_7)}(I) = {id}` (hence `Stab_{Aut(C_7^{boxtimes d})}(I) = {id}`, zero translation period, strictly chiral).
   - All 3 Family B sets (`M=96, 290, 842`) have exact `|Aut(I)| = 2`, generated solely by the orientation-reversing coordinate swap `tau_01` (`det = -1`), zero translation period, and **all 7 1D slices positive** (no empty slices).
   - Both Family C mirror-slice sets (`d=5: M=324 = 3·108`, `d=6: M=1101 = 3·367`, `99.28%` of staged `1109`) have exact `|Aut(I)| = 2`, generated solely by `R_0: x_0 -> -x_0` (`det = -1`), with 4 empty 1D slices (`x_0 in {1, 3, 4, 6}`).
2. **Notable diagnostic surprise (`numerical` FFT):**
   - Staged records `d5_367` and `d6_1109` are technically chiral (`|Aut|=1`) yet strongly *quasi*-symmetric: `d5_367` reaches `0.7003` even and `0.6839` odd overlap (`Ch_det = 0.3161`) across all `64,538,880` elements of `D_14^5 rtimes S_5`; `d6_1109` reaches `0.6348` odd overlap (`Ch_det = 0.3652`).
   - Family A breaks quasi-periodicity, quasi-inversion, quasi-mirror symmetry, AND heavy Fourier peaks (`>= 0.5M` modes = `0` for `M=100, 317, 950, 1020`, `89`, `262`), achieving up to `Ch_det = 0.7855` (`d=5, M=317`) and `12.3x` lower `max_t` (`d=5, M=262`).
   - **Robust invariant:** Despite obliterating periodicity, linear/affine symmetry, inversion symmetry, and heavy individual Fourier modes, bulk `b=1` and `b=1..3` Parseval shares (`b = #{j : min(chi_j, 7-chi_j) == 3}`) remain nearly unchanged (`d=4: 0.55–0.62`, `d=5: 0.46–0.52`, `d=6: 0.38–0.384`; `b=1..3: 0.87–0.93`).
3. **Not proved / killed assumptions:**
   - These finite constructions **kill** any proof strategy assuming large independent sets in `C_7^{boxtimes 4..6}` must be periodic, quasi-periodic, centrally symmetric, linearly/affinely symmetric, have heavy `>= 0.5M` Fourier modes, be chiral, or be achiral.
   - `d=6` `B_6` overlap scan is **structured non-exhaustive** (unlike `d=4, 5`, which are exhaustive).
   - This does **not** settle `Theta(C_7)` or prove an all-`d` upper/lower bound.
