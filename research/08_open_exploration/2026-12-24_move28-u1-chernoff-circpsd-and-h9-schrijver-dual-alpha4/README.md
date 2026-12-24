# Move 28 — Full-Row-Rank `RLT-3/4 + CircPSD`, Chernoff Tilt, `B_1..B_12` `min mu/n`, 1-Edge `H_9^+` Schrijver Theorem & Seeded `alpha(H^4)`

**Date:** 2026-12-24  
**Status:** Verified (**`34/34 PASS, 0 FAIL`**, independent zero-shared-code local verifier [`checks/verify_move28.py`](checks/verify_move28.py))  
**Compute:** `wick` CPU (32-thread AMD Ryzen 9 9950X, `CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3 -B -W error`, `uint8` `Z/256Z` bitshift-add + mod-`q` lookup tables, parallel `clarabel` + `highs-ipm`); scratch cleaned (`WICK CLEAN`).

## Question
1. **Track 28A (`u_1`-Face Collision Floor `||p||_2^2 <= 7^{-2n/3}`):**
   - After removing linear redundancy and fixing `1/N` scaling + `tol=1e-7` numerical leakage, what are the true `RLT-3`, `RLT-3+CircPSD`, and `RLT-4` bounds on `C_5^2..3` and `C_7^1..4` — specifically, does `RLT-3` actually collapse at `C_7^4`?
   - How tight is the `u_1`-face Chernoff tilt curve `F_n(s)` and `min mu/n` across `RLT-3/4`, primal witnesses, and `B_1..B_12`?
2. **Track 28B (`H_9 <= C_7` Pinch Graph & Schrijver Anatomy):**
   - Which exact active non-edges `F` explain Move 26A's 8-digit coincidences between `vt'(H_9)`, `vt(P37_12)`, `vt(SA_v9_7)`, `vt(SA_v10_3)` and between `vt'(H_12)` and `vt'(H_12b)`?
   - How high can seeded C++ bit-sliced search push `alpha(H^4)` lower bounds for `C_7, H_8, H_9`?

## Track 28A — Results ([`move28a_chernoff_tilt_circpsd_wick.py`](move28a_chernoff_tilt_circpsd_wick.py))

### 1. Major Numerical Catch — Move 27A Erratum Root Cause
Move 27A used unscaled `b_eq[0] = 1/N` (`1/343` on `C_7^3`, `1/2401` on `C_7^4`) with HiGHS's default `primal_feasibility_tolerance = 1e-7` on rank-deficient raw cosine/sine systems. Against large dual norms (`~1.6e4`), allowing `x_j = -1e-7` leaked directly into the objective:
- Controlled proof on `RLT-3 C_7^3`: at `tol=1e-7`, normalized `b_eq[0]=1` gives `0.8973812` while unscaled `1/343` gives **`0.9783204`**; tightening to `tol=1e-9`/`1e-10` locks both to **`0.8973810934`**.
- Fix in Move 28A: `uint8` (`Z/256Z`) bitshift-add + mod-`q` LUT construction (zero `float64` `pts @ w` matmuls), row-normalized `b_eq[0]=1`, two-stage SVD/pivoted-QR exact full-row-rank extraction (`A_k`), dual-solver agreement (`highs-ds == highs-ipm` for `n <= 3` and `RLT-4`; `highs-ipm` + `clarabel` with exact weak-duality certificates `rigorous_dual_bound` using `sum z_j <= 2` / `<= 3` for `C_7^4`).

### 2. Verified `RLT-3`, `RLT-3+CircPSD`, and `RLT-4` Table (`F_0 = vartheta^n * ||p||_2^2`)

| Hierarchy | Graph | Raw -> Rank / Vars (cond) | `F0` plain | `F0` CircPSD | `min_mu/n` plain | `min_mu/n` CircPSD | Verification |
|---|---|---:|---:|---:|---:|---:|---|
| `RLT-3` | `C_5^2` (G1) | `49 -> 23 / 31` (`7.0`) | **1.00000000** | 1.00000000 | **0.000000** | 0.000000 | `diff=2.7e-15, err=4.9e-17` |
| `RLT-3` | `C_5^3` | `234 -> 68 / 115` (`16.7`) | 0.93073596 | 0.93073596 | 0.041100 | 0.041100 | `diff=6.6e-15, err=7.2e-17` |
| `RLT-3` | `C_7^1` | `21 -> 11 / 12` (`6.5`) | 0.82606886 | 0.82606886 | 0.173931 | 0.173931 | `diff=0.0e+00, err=9.7e-17` |
| `RLT-3` | `C_7^2` | `229 -> 72 / 83` (`19.1`) | 0.82629070 | 0.82629070 | 0.138099 | 0.138099 | `diff=0.0e+00, err=1.1e-16` |
| `RLT-3` | `C_7^3` | `2269 -> 448 / 584` (`105.5`) | **0.89738109** | **0.89737551** | 0.069630 | 0.069844 | `diff<=1.3e-10, err=1.3e-15` |
| **`RLT-3`** | **`C_7^4`** | `19981 -> 2389 / 3704` (`494.7`) | **0.98718605** (`rig<=0.991104`) | **0.98692567** (`rig<=0.992501`) | **0.008586** (`rig>=0.008566`) | **0.009026** (`rig>=0.008976`) | `highs-ipm kOptimal, err<=2.7e-13, gap<=2.7e-9` |
| `RLT-4` | `C_5^2` (G1) | `260 -> 135 / 174` (`39.8`) | 1.00000000 | 1.00000000 | — | 0.000000 | `diff=0.0e+00, err=4.2e-17` |
| `RLT-4` | `C_7^1` | `59 -> 30 / 32` (`10.6`) | 0.79410718 | 0.79410718 | — | 0.205893 | `diff=0.0e+00, err=1.5e-16` |
| `RLT-4` | `C_7^2` | `2003 -> 811 / 891` (`189.6`) | **0.75853224** | **0.75853224** | — | 0.169382 | `val_n2=0.06891415, diff=4.6e-14, err=3.7e-16` |

- **Main Theorem-Shaping Finding (`RLT-3 C_7^4 < 1.0`):** `RLT-3` does **NOT** collapse to `1.0` at `C_7^4`! Both independent IPMs rigorously dual-certify `F0_plain < 1.0` and `F0_circpsd < 1.0`:
  - `highs-ipm` (`kOptimal`, `err <= 2.71e-13`, `min_x >= -7.08e-10`): `F0_plain <= 0.991104 < 1`, `F0_circpsd <= 0.992501 < 1`, `min_mu_plain >= 0.008566 > 0`, `min_mu_circpsd >= 0.008976 > 0`.
  - `clarabel` (`AlmostSolved`, `err ~ 2e-7`, `min_x ~ -2.8e-8`): independently certifies `F0_plain <= 0.993892 < 1`, `F0_circpsd <= 0.994027 < 1`, `min_mu_plain >= 0.004573 > 0`, `min_mu_circpsd >= 0.004430 > 0`. (Its `0.0067` excess above `highs-ipm`'s `0.987186` lies strictly above `highs-ipm`'s rigorous dual upper bound `0.991104`, confirming residual leakage.)
- **`CircPSD` marginal effect:** zero at `n = 1, 2`; `-5.6e-6` on `C_7^3` (`min_xhat: -9.0e-4 -> 0`); **`-0.000260` on `C_7^4`** (`min_xhat: -7.05e-3 -> 0`, and lifts `min_mu/n` by `+0.000440`, `+5.1%`).

### 3. Chernoff Tilt Curves `F_n(s) (psi_lb)` (`s_frac = s / u_1` in `[0.0, 0.25, 0.5, 0.75, 0.9]`)
- `C_5^2`: `1.000000` identically across all `s_frac`.
- `C_5^3`: `0.930736 (-0.0239) -> 0.935381 (-0.0223) -> 0.948827 (-0.0175) -> 0.971296 (-0.0097) -> 0.988007 (-0.0040)`.
- `C_7^1`: `0.826069 (-0.1911) -> 0.869552 (-0.1398) -> 0.913034 (-0.0910) -> 0.956517 (-0.0445) -> 0.982607 (-0.0175)`.
- `C_7^2`: `0.826291 (-0.0954) -> 0.844566 (-0.0845) -> 0.880394 (-0.0637) -> 0.934350 (-0.0340) -> 0.972889 (-0.0137)`.
- `C_7^3`: `0.897376 (-0.0361) -> 0.900535 (-0.0349) -> 0.917803 (-0.0286) -> 0.952347 (-0.0163) -> 0.979736 (-0.0068)`.

### 4. Primal Chernoff CGF, Conditional-`l2`, and `B_1..B_12` Exact `min_mu/n` Plateau
- **`B_1..B_12` `min_mu/n`:** exact constant plateau **`0.234113`** (`H2/n = 1.465983`, `b0_err <= 5.6e-15`) for **every** `n = 1..12` — matching `p_1` exactly!
- Primal candidates (`C_7`):
  - `p1` (`n=1`): `mu/n=0.23411, psi(0.5)=-0.09664, psi(2)=-0.22618, psi(inf)=-0.26672, max_slice=0.09085`
  - `p2*_maxL2` (`n=2`): `mu/n=0.27913, psi(0.5)=-0.10135, psi(2)=-0.18409, psi(inf)=-0.19621, max_slice=0.08919`
  - `H_3` (`n=3`): `mu/n=0.25475, psi(0.5)=-0.07351, psi(2)=-0.09773, psi(inf)=-0.09801, max_slice=0.14286`
  - `H3_x_p1` (`n=4`): `mu/n=0.24959, psi(0.5)=-0.07929, psi(2)=-0.12984, psi(inf)=-0.14019, max_slice=0.09085`
  - `Lean35_optL2` (`n=5`): `mu/n=0.43327, psi(0.5)=-0.15569, psi(2)=-0.24044, psi(inf)=-0.24327, max_slice=0.14144`
  - `P5_stat_maxL2` (`n=5`): `mu/n=0.32975, psi(0.5)=-0.10979, psi(2)=-0.16920, psi(inf)=-0.17434, max_slice=0.14588`

## Track 28B — Results ([`move28b_h9_schrijver_dual_and_alpha4_wick.py`](move28b_h9_schrijver_dual_and_alpha4_wick.py))

### 1. Exact 1-Edge Schrijver Theorem
Adding the active dual non-edges `F` from `vartheta'(H)` yields `H^+ = H + F` with `|vt(H^+) - vt'(H)| <= 1.8e-11` across all 10 graphs:
- **`H_9^+ = H_9 + {1 edge}`** (`|F| = 1`, `vt(H_9) = 3.313539`, `vt'(H_9) = vt(H_9^+) = 3.308519`, `err = 5.9e-12`).
- Mutual co-homomorphism equivalence (`fwd=True, bwd=True` on every pair):
  - **`H_9^+ <-> P37_12 <-> SA_v9_7 <-> SA_v10_3`** — completely explains Move 26A's 8-digit coincidences at `3.30851852`!
  - **`H_12^+ <-> H_12b^+`** (`|F|=9` and `|F|=7`) — completely explains `vt'(H_12) == vt'(H_12b) == 3.31093041`!
  - `P29_12^+ <= H_9` (`fwd=True, bwd=False`), `P29_12^+` incomparable with `H_8`.

### 2. Seeded C++ Bit-Sliced `alpha(H^4)` Lower Bounds (independent pairwise check passed)
- `C_7^4 >= 106` (`rate = 3.208680`, 2 short of known `108`)
- `H_8^4 >= 102` (`rate = 3.177972`)
- `H_9^4 >= 102` (`rate = 3.177972`)

## Artifacts
- Scripts: [`move28a_chernoff_tilt_circpsd_wick.py`](move28a_chernoff_tilt_circpsd_wick.py), [`move28b_h9_schrijver_dual_and_alpha4_wick.py`](move28b_h9_schrijver_dual_and_alpha4_wick.py)
- Outputs: [`move28a_chernoff_tilt_circpsd_wick_out.json`](move28a_chernoff_tilt_circpsd_wick_out.json), [`move28b_h9_schrijver_dual_and_alpha4_wick_out.json`](move28b_h9_schrijver_dual_and_alpha4_wick_out.json)
- Independent verifier: [`checks/verify_move28.py`](checks/verify_move28.py) (`34/34 PASS, 0 FAIL`)
