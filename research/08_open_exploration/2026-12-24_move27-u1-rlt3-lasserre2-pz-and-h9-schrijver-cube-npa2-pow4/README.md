# Move 27 — Breaking Degree-2 Shor on $\mathcal{P}_n$ (`RLT-3/4`, `Lasserre-2`, `PHASE 9` PZ Audit) & `H_9` Schrijver Cube / `core_NPA2` / `alpha(H^4)`

**Date:** 2026-12-24  
**Status:** Verified (`25/25 PASS`, independent zero-shared-code local verifier [`checks/verify_move27.py`](checks/verify_move27.py))  
**Compute:** `wick` CPU (`CUDA_VISIBLE_DEVICES=""`, system Python `/usr/bin/python3 -B -W error`, OpenMP C++ bit-sliced `alpha4_ils`); scratch cleaned (`WICK CLEAN`).

## Question
1. **Track 27A (`u_1`-Face Collision Floor `||p||_2^2 <= 7^{-2n/3}`):**
   - Does `PHASE 9`'s Paley–Zygmund second-moment condition $1 - \mu^2/E_q[a^2] \le m_n^{1/16}$ hold for all $n$?
   - Does moving beyond degree-2 Shor/DNN (which collapses to $\vartheta(C_7)^{-n}$ at $n=1$) via **pure LP `RLT-3` / `RLT-4`** or **Lasserre-2 SDP** yield a non-collapsing dual bound as $n$ grows?
2. **Track 27B (`H_9 <= C_7` Pinch Graph):**
   - Does `H_9`'s strict Schrijver gap ($\vartheta'(H_9) = 3.308519 < \vartheta(H_9) = 3.313539$) close or persist at $k=3$ ($\vartheta'(H_9^3)^{1/3}$)?
   - How does 2-block synchronous tracial NPA-2 (`core`, Move 2 `exp206`) order `H_8^2`, `H_9^2`, and `C_7^2`?

## Track 27A — Results ([`move27a_u1_rlt3_lasserre2_and_pz_wick.py`](move27a_u1_rlt3_lasserre2_and_pz_wick.py), [`move27a_rlt_scaling_wick.py`](move27a_rlt_scaling_wick.py))

### 1. Exact `PHASE 9` Paley–Zygmund Second-Moment Audit (**REFUTED** for all-$n$)
- Cross-checked exact FFT eigenvalue-derivative formula vs explicit $O(N^2)$ pair-law sum at `n=1,2,3` (`err <= 4.4e-16`, `sum_q = 1`).
- For ANY product law $p^{\otimes n}$, $\mu = n\mu_1$, $\mathrm{Var} = n\mathrm{Var}_1$, so $1 - \mu^2/E_q[a^2] = \Theta(1/n)$ **necessarily** crosses above $m_n^{1/16} = \vartheta^{-n/16} = e^{-cn}$:
  - **`H_3^k` breaks PZ at `k=4` (`n=12`):** `pz_ub = 0.422418 > 0.406795` (while `q_diag = 0.308468` decays exponentially!).
  - **`p_1^n` breaks PZ at `n=64`:** `pz_ub = 0.04863 > 0.00825`.
  - Verdict: Paley–Zygmund is a dead end for all-$n$; concentration requires Chernoff/higher-moment or direct Rényi-2 structure.

### 2. Breaking Degree-2 Shor — Exact `RLT-3`, `RLT-4`, `Lasserre-2` Scaling (`duality_gap <= 1.75e-15` across all 10 LPs)

- **Baseline Degree-2 Shor/DNN:** `C_7^1 = 0.30141661 (= vt^-1)`, `C_7^2 = 0.09085198 (= vt^-2)`, `C_5^2 = 0.20000000 (= vt_5^-2)`.
- **PSD adds ZERO at `n = 1, 2`:** `RLT-3 C_7^1 = RLT-3+PSD C_7^1 = 0.2489908750`, `RLT-4 C_7^1 = 0.2393570927 == Lasserre-2 C_7^1 = 0.23935712`, and `Trans-RLT3 C_7^2 = Trans-RLT3+CircPSD C_7^2 = 0.0750701400`.

| Hierarchy | Graph | Value | Root (`val^{1/n}`) | Ratio vs $\vartheta^{-n}$ | Ratio vs $q^{-2n/3}$ | $H_2/n$ LB | Vars / Eqs |
|---|---|---:|---:|---:|---:|---:|---:|
| `RLT-3` (`B_n×S_3`) | `C_5^1` | 0.3527864045 | 0.3527864 | 0.7888544 | 1.031554 | 1.041892 | 8 / 10 |
| `RLT-3` (`B_n×S_3`) | `C_5^2` (G1) | **0.2000000000** | 0.4472136 | **1.0000000** | 1.709976 | 0.804719 | 31 / 49 |
| `RLT-3` (`B_n×S_3`) | `C_5^3` | 0.0832480450 | 0.4366412 | 0.9307414 | 2.081201 | 0.828644 | 115 / 234 |
| `RLT-3` (`B_n×S_3`) | `C_7^1` | 0.2489908750 | 0.2489909 | **0.8260689** | 0.911134 | 1.390339 | 12 / 21 |
| `RLT-3` (`B_n×S_3`) | `C_7^2` | 0.0750701400 | 0.2739893 | **0.8262907** | 1.005228 | 1.294666 | 83 / 229 |
| `RLT-3` (`B_n×S_3`) | `C_7^3` | 0.0248813171 | 0.2919383 | **0.9085981** | 1.219185 | 1.231213 | 584 / 2,269 |
| **`RLT-3` (`B_n×S_3`)** | **`C_7^4`** | **0.0082540809** | **0.3014166** | **1.0000000** | **1.480006** | **1.199262** | 3,704 / 19,981 |
| `RLT-4` (`B_n×S_4`) | `C_5^2` (G1) | 0.2000000000 | 0.4472136 | 1.0000000 | 1.709976 | 0.804719 | 174 / 260 |
| `RLT-4` (`B_n×S_4`) | `C_7^1` | 0.2393570927 | 0.2393571 | 0.7941072 | 0.875881 | 1.429799 | 32 / 59 |
| **`RLT-4` (`B_n×S_4`)** | **`C_7^2`** | **0.0695075281** | **0.2636428** | **0.7650635** | **0.930742** | **1.333160** | 891 / 2,003 |

- **New Exact Phenomenon:** Fixed-degree **`RLT-3`** breaks degree-2 Shor cleanly at `n=1,2,3` (`0.8261 -> 0.8263 -> 0.9086`), **then collapses EXACTLY to $\vartheta(C_7)^{-4} = 0.0082540809$ at `n = 4`** (`duality_gap = 1.73e-18`, `eq_res = 3.79e-16`)! **`RLT-4`** pushes strictly below `7^{-4/3}` at `n = 2` (`0.7651x` of `vt^-2`, `0.9307x` of `7^{-4/3}`), mirroring how `IDel_k` collapses once `n` exceeds the degree-dependent threshold.

> **Erratum (2026-12-24, caught and fixed in [Move 28](../2026-12-24_move28-u1-chernoff-circpsd-and-h9-schrijver-dual-alpha4/README.md)):** Move 27A's `b_eq[0] = 1/N` scaling combined with HiGHS's default `primal_feasibility_tolerance = 1e-7` allowed negative-`x` leakage against large dual norms (`~1.6e4`), inflating `RLT-3 C_7^3`, `RLT-4 C_7^2`, and **falsely collapsing `RLT-3 C_7^4` to `1.000000`**. With exact full-row-rank normalization (`b_eq[0]=1`, `tol=1e-9`, verified dual certificates), true values are **`RLT-3 C_7^3 = 0.89738109`**, **`RLT-4 C_7^2 = 0.75853224`** (`val_n2 = 0.06891415`), and **`RLT-3 C_7^4 = 0.98718605`** (rigorously dual-bounded **`<= 0.991104 < 1.0`**; `CircPSD = 0.98692567`).
- **Fourier norms on $\mathbb{Z}_7^n \setminus B_0$:** `H_3` saturates `M_2^{1/3} = 7^{1/3} = 1.91293`, `l_4^4 = 7.0`, `l_inf^{1/3} = 1.0`, `M_2/l_1 = 1.0`; `Lean35_optL2` gives `M_2^{1/5} = 1.65430`, `full_C7_4` (`H_3 ⊗ p_1`) gives `M_2^{1/4} = 1.83393`.

## Track 27B — Results ([`move27b_h9_schrijver_npa2_and_pow4_wick.py`](move27b_h9_schrijver_npa2_and_pow4_wick.py))

### 1. Exact $B_k$-Reduced Schrijver $\vartheta'(H^2, H^3)$
- **`H_8` (`|Aut|=2`):** `B_2` calibration `vt'(H_8^2) = 10.90118965` (`err = 4.1e-6`); `B_3` **`vt'(H_8^3) = 35.99240044`** (`cbrt = 3.30169489 == vt(H_8) = 3.30169434`, `6.9s`).
- **`H_9` (`|Aut|=2`):** `B_2` calibration `vt'(H_9^2) = 10.94717525` (`err = 1.9e-6`); `B_3` **`vt'(H_9^3) = 36.22430060`** (**`cbrt = 3.30877069`**, strictly climbing: `3.308519 -> 3.308651 -> 3.308771`, still **`0.004768` below `vt(H_9) = 3.313539`**, `46.5s`).

### 2. 2-Block `core` Synchronous Tracial NPA-2 on $H^2$ (matching Move 2 `exp206`)
- `C_5^2`: **`4.999914`** (exact `5.0`, `0.48s`)
- `C_7^2`: **`10.303852`** (`sqrt = 3.209961`, matches Move 2's `10.302820`, `13.6s`)
- `H_8^2`: **`10.149042`** (`sqrt = 3.185756`, `nv=10, np=207, nt=2307`, `258s`)
- `H_9^2`: **`10.235154`** (`sqrt = 3.199243`, `nv=15, np=328, nt=4571`, `1693s`)
- Strict co-homomorphism ordering **`10.1490 < 10.2352 < 10.3039`** (`H_9` closes **55.6%** of the `core_NPA2` gap from `H_8^2` to `C_7^2`).

### 3. Quick Bit-Sliced C++ `alpha(H^4)` Lower Bounds (`1–5s` unoptimized 1-for-2 ILS)
- `C_7^4 >= 101` (`rate = 3.170154`, `1.09s`; known exact `108` — note these are weak ILS lower bounds, NOT upper bounds!).
- `H_8^4 >= 96` (`rate = 3.130169`, `3.26s`), `H_9^4 >= 94` (`rate = 3.113737`, `5.65s`).

## Artifacts
- Scripts: [`move27a_u1_rlt3_lasserre2_and_pz_wick.py`](move27a_u1_rlt3_lasserre2_and_pz_wick.py), [`move27a_rlt_scaling_wick.py`](move27a_rlt_scaling_wick.py), [`move27b_h9_schrijver_npa2_and_pow4_wick.py`](move27b_h9_schrijver_npa2_and_pow4_wick.py)
- Outputs: [`move27a_u1_rlt3_lasserre2_and_pz_wick_out.json`](move27a_u1_rlt3_lasserre2_and_pz_wick_out.json), [`move27a_rlt_scaling_wick_out.json`](move27a_rlt_scaling_wick_out.json), [`move27b_h9_schrijver_npa2_and_pow4_wick_out.json`](move27b_h9_schrijver_npa2_and_pow4_wick_out.json)
- Independent verifier: [`checks/verify_move27.py`](checks/verify_move27.py) (`25/25 PASS`)
