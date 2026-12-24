# Move 31 — `RLT-3 + off_0^{(j)} = 0` (`S1` / Repaired `T4-1`), Keying-Invariant Case B (`C_7^{2..9}`), & `T2-2` / `T2-1b*` (`C_7^{4..6}`)

**Date:** 2026-12-24  
**Status:** Verified (**`35/35 PASS, 0 FAIL`**, independent zero-shared-code local verifier [`checks/verify_move31.py`](checks/verify_move31.py))  
**Compute:** `wick` CPU (32-core AMD Ryzen 9 9950X, `CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3 -B -W error`, `uint8 Z/256Z` bitshift LUTs + batched $O(N\log N)$ pure-FFT Dykstra PGA + `highs-ipm`/`highs-ds`/`clarabel`); scratch cleaned (`WICK CLEAN`).  
**Scope:** `Unrestricted Theta(C_7) < vartheta` (Paradox 1 + repaired FLT `T4-1` Paradox 4).

## Track 31A — `RLT-3 + off_0^{(j)} = 0` & `edge_zero` ([`move31a_rlt3_off0_wick.py`](move31a_rlt3_off0_wick.py))

Injected exact same-coordinate conflict zeroing `off_0^{(j)}(p) = 0` (`z_2(0, u) = 0` for `1 <= ||u||_0 <= n-1, ||u||_inf <= 1`, severing `p_2*` / `H_3` while preserving every true independent set!) and full `edge_zero` (`1 <= ||u||_0 <= n`) into Move 28A's row-normalized (`b_eq[0] = 1`) full-row-rank `RLT-3`:

| Graph | `plain` `F_0` (`rig_dual`) | `off0_zero` `F_0` (`rig_dual`) | `plain` `min_mu/n` | `off0_zero` `min_mu/n` (lift) | `edge_zero` |
|---|---:|---:|---:|---:|---|
| `C_5^2` (`G1`) | `1.00000000` | `1.00000000` | `0.000000` | `0.000000` | **FEAS (`1.0`)** |
| `C_7^1` | `0.82606886` | `0.82606886` | `0.173931` | `0.173931` | FEAS (`1.0`, `D_0(7,1)=vt_7`) |
| `C_7^2` | `0.82629070` | **`0.82435549`** | `0.138099` | **`0.175645` (`+27.2%`)** | **INFEASIBLE** |
| `C_7^3` | `0.89738109` (`psd: 0.897376`) | **`0.88967171` (`psd: 0.889049`)** | `0.069630` (`psd: 0.069844`) | **`0.110328` (`psd: 0.110951`, `+58.8%`)** | **INFEASIBLE** |
| **`C_7^4`** | `0.98718605` (`rig<=0.991104`) | **`0.98718179` (`rig<=0.987456`, `psd<=0.987000`)** | `0.008586` (`psd: 0.009026`) | **`0.012818` (`psd: 0.013075`, `+49.3%`)** | **INFEASIBLE (`highs-ipm` & `clarabel`)** |

- **Exact 3-way identity verified in `RLT-3` (`off_0 = 0`):** $F_0 + \mu = 1.000000000000$ (`C_7^2, C_7^3`) and `0.9999999791` (`C_7^4`, `eq_err = 2.77e-16` on `CircPSD`).
- **Promotion verdict:** `off0_zero` cleanly lifts `min_mu/n` by **`+27%` to `+59%`** and tightens `C_7^4`'s rigorous dual UB from `0.991104 -> 0.987456` (`CircPSD: 0.987000`), and **kills `edge_zero` on `C_7^{2,3,4}`** (`clarabel` also certifies `C_7^4` `< 0.9911`), **yet fixed-degree `RLT-3` `max F_0` still climbs steeply `0.824 -> 0.889 -> 0.987` toward `1.0`.**

## Track 31B — Keying-Invariant Case B Across 9 Pure-Kernel Independent Sets ([`move31b_keying_inv_caseb_wick.py`](move31b_keying_inv_caseb_wick.py))

All 9 independent sets (`C_5^2 I_5`, mandatory `C_5^4` nonlinear keyed-flat control, and pure-kernel Lean sets `C_7^{2..6,8,9}` from `ShannonC7/`) passed exact `uint8` pairwise independence checks and `(vt/q)^n`-corrected Step-3 residual `<= 8.67e-17` (for `d <= 6` exact FFT):

| Set | `M` | `E_add / M^3` | `R_{U^3}` (`||1_I||_{U^3}^8 / delta^4`) | `max |phat|^2` (`nz`) | Max `1D` coset density | Step-3 err |
|---|---:|---:|---:|---:|---:|---:|
| `C_5^2 I_5` | `5` | `1.000000` | `1.000000` | **`1.000000`** | **`1.0000` (`5/5`)** | `4.77e-17` |
| **`C_5^4` keyed-flat** | `25` | **`0.360000`** *(killed)* | **`0.104000`** *(killed!)* | **`1.000000`** | **`1.0000` (`5/5`)** | `2.90e-17` |
| `C_7^2 I_10` | `10` | `0.470000` | `0.144000` | `0.548461` | `0.5714` (`4/7`) | `8.67e-17` |
| `C_7^3 I_33` | `33` | `0.247461` | `0.025996` | `0.471587` | `0.7143` (`5/7`) | `3.30e-17` |
| `C_7^4 I_108` | `108` | `0.202538` | `0.014594` | `0.480645` | `0.5714` (`4/7`) | `3.99e-17` |
| `C_7^5 I_367` | `367` | `0.136466` | `0.004988` | `0.442102` | `0.5714` (`4/7`) | `2.08e-17` |
| **`C_7^6 I_1109`** | `1,109` | `0.040406` | `0.000403` | **`0.461291`** *(exact FFT)* | `0.5714` (`4/7`) | **`3.69e-18`** |
| `C_7^8 I_12119` *(MC)* | `12,119` | `0.028034` | `0.000106` | `>= 0.234748` *(204k chars)* | `0.5714` (`4/7`) | — |
| `C_7^9 I_39652` *(MC)* | `39,652` | `0.023570` | `0.000063` | `>= 0.131827` *(204k chars)* | `0.5714` (`4/7`) | — |

- **Key discovery:** **Gowers `R_{U^3}` is ALSO killed by nonlinear keying** (`C_5^4` keyed-flat `= 0.104000`, `0.104^k -> 0` on tensor powers, just like `E_add/M^3 = 0.360000`). **Only `max_{xi != 0} |phat(xi)|^2` (`1.0000` on `C_5^4` keyed-flat, `0.44–0.55` exact on `C_7^{2..6}`) and max `1D` affine coset density (`5/5` on `C_5^4`, `4/7–5/7` across all `C_7^{2..9}`) survive keying cleanly!**

## Track 31C — `T2-2` Markov Coupling & `C_7^6` (`N = 117,649`) Pure-FFT Envelopes ([`move31c_t22_t21b_envelopes_wick.py`](move31c_t22_t21b_envelopes_wick.py))

- **`C_7^6` (`N = 117,649`, pure-FFT Dykstra PGA, `b0_err <= 1.39e-16`):**
  - `min_mu / 6 = 0.194034` (exact **`p_2*^3`**, `supp = 9,261`, `F_u1sq = 0.600814`, `F0 = 0.336198`) — zero entangled gain across `n = 1..6`!
  - `min_Hgap = 0.098012` (exact **`H_3^2`**, `supp = 2,401`, `F0 = 0.555399`)
  - **`max_Fu1sq = 0.622192` (`H_3^2`)** — `H_3` overtakes `p_2*` on `F_n(u_1^2)` starting at `n = 5` (`H_3 ⊗ p_2* = 0.665593 > p_2*^2 ⊗ p_1 = 0.637836`)!
- **Exact `S` multiplicities (`M(p) = dim ker(I - S)`):** `C_5^2 I_5: 5`, `C_7^1 p_1: 2` (`F_u1sq = 0.895810`), `C_7^2 p_2*: 2` (`0.843814`), `C_7^3 H_3: 7` (`0.788791`). By Kronecker multiplicativity, `M(p_2*^2) = 4`, `M(H_3 ⊗ p_1) = 14`, `M(p_2*^2 ⊗ p_1) = 8`, `M(H_3 ⊗ p_2*) = 14` *(note: raw `eigsh(k=10)` in 31C undercounted degenerate `1.0` eigenvalues on `H_3 ⊗ p_1`, `p_2*^2 ⊗ p_1`, `H_3 ⊗ p_2*`; verified exactly in `verify_move31.py`)*.
- **`T2-1b*` sweep (`C_7^4, C_7^5`):** `max_Gamma_seen = 0.350260` (no law beat `p_2*`; `C7_4_lin_test_j0` had `b0_err = 1.0`, honestly flagged).

## Artifacts
- Scripts: [`move31a_rlt3_off0_wick.py`](move31a_rlt3_off0_wick.py), [`move31b_keying_inv_caseb_wick.py`](move31b_keying_inv_caseb_wick.py), [`move31c_t22_t21b_envelopes_wick.py`](move31c_t22_t21b_envelopes_wick.py)
- Outputs: [`move31a_rlt3_off0_wick_out.json`](move31a_rlt3_off0_wick_out.json), [`move31b_keying_inv_caseb_wick_out.json`](move31b_keying_inv_caseb_wick_out.json), [`move31c_t22_t21b_envelopes_wick_out.json`](move31c_t22_t21b_envelopes_wick_out.json)
- Independent verifier: [`checks/verify_move31.py`](checks/verify_move31.py) (`35/35 PASS, 0 FAIL`)
