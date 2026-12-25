# Move 50 — Unified Zero-Matmul Convocation 12 Falsifier (`M-T4-1`, `C_1^{opt}`, `d=7,8` Nulls & `Chunk 23`)

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 23/23, 0 FAIL` · `wick` 32c CPU · **`WICK_CLEAN`** · Zero conic solver · **AST `0` viol**) |
| Started | 2026-12-25 |
| Question | Execute Convocation 12 §5.1 unified zero-matmul falsifier (`50-A + 50-B`) on `wick` 32c CPU: fix `m49b` saddle/suboptimality rows, test `M-T4-1` anisotropic staircase on $s_0 \in [0.560, 0.580]$, `C_1^{opt}`, `kappa_n`, 5-graph calibration, `d=7,8` `loc_sadd_cond` nulls, `W_B0_frac` sandwich, repaired `Chunk 23` (`I_1118` vs `I_1120`, `I_3686`, `I_12143`), `P_1(y)` & `ext_1`. |
| Builds on | Convocation 12 (`50723b2c7`, [`06_A2_conv12_contradiction_blueprint.md`](../2026-12-25_convocation12-all-n-contradiction-theorem-design/memos/06_A2_conv12_contradiction_blueprint.md)), Move 49 (`486daa4d8`), `m49b` audit (`A1`) |
| Assumption it breaks | Replaces `T4-KILL-1`-vulnerable `s=u_1` proxies with strictly `s_0 > u_1` (`M-T4-1` kink-safe coordinate staircase, zero `C_1/G2` requirement); breaks single-start saddle traps via cascading optimal product seeding; separates `I_1118` vs `I_1120` and removes `49A`'s missing `d=7,8` null confound. |
| Hardware / Hygiene | Remote `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `/usr/bin/python3`, `gcc 15.2.0`), wiped afterward (**`WICK_CLEAN`**). Local verifier single-threaded `-B -W error`. **Zero-matmul AST:** `2` files, `14,916` nodes, **`0` violations** (Python + embedded C99). |

## Binary Verdicts (Against Convocation 12 §5.1)

| Gate | Verdict | Exact Evidence |
| :--- | :--- | :--- |
| **Calibration (5 graphs)** | **`PASS`** | `KF_chiral` (`p=1`) & `I_3^{ch}(f)` (`p=1`): `bar_mu = 0.00e+00`, `W_B0 <= 2.81e-31`, `np2 <= 1.56e-16`, `ext_1 = 0`. `Cbar_7^2` aniso: `Psi(0) = 4.451747 -> Psi(1) = 4.000000`. `G_27`: `B_1(0.50) = 0.3868`, `np2 = 0.2635`, `R_B0 = 0.5000`. |
| **`50-A` `M-T4-1` / `[0.560, 0.580]`** | **`ADVANCE_51C_OPEN_LEMMA_T41`** | At `s_0 = 0.580`: `bar_mu = 0.1625–0.1718` flat across `C_7^{2..7}`, `B_half = 0.0839–0.1602 >= 0.008`, `Delta(0.58) >= 0.1973` on `C_7^{5..8}`, `M-T4-1a` `ineq_ok = True` (`30/30` pairs). |
| **`50-A` `C_1` / `C_1^{opt}` / `LC`** | **`C1_MIN=+0.000e+00 C1OPT_MIN=+1.379e-02 LC_OK=True`** | Zero violations across `C_7^{1..8}` AND `40/40` `C_7^3` random local-KKT basins (`min_C1=+0.20238, min_C1opt=+0.30308, min_Phi3=+0.71145`). |
| **`50-B` `loc_sadd_cond` nulls** | **`ANOMALY_GT_3SIGMA_RUN_51B`** | `C_7^7`: `I_3686 = 0.2530` (**med `0.2597`**, min `0.2132`, max `0.3077`) vs null `0.2656 ± 0.0001` (**`z = -106.64`**). `C_7^8`: `I_12143 = 0.2452` (**med `0.2507`**, min `0.2166`, max `0.3081`) vs null `0.2664 ± 0.0002` (**`z = -95.73`**). |
| **`50-B` `Chunk 23` (`T1-RII`)** | **`CLOSE_NAIVE_T1_RII`** | `R_B0` rises `0.7396 -> 0.9534 (I_3686) -> 0.9718 (I_12143)` and `gamma_tilt` stays `0.66304–0.68778 <= 0.72511`, **but** `norm_p2_B0_rel` drops `0.2226 -> 0.1361 (I_3686) -> 0.1063 (I_12143) < 0.15`. |

## Key Tables

### 1. Part 50-A — Isotropic `C_7^{1..8}` & `kappa_n = (s_{1/2} - u_1) / eps_n`

| Graph | $M$ | $\varepsilon_n$ | $s_{1/2}$ | $\kappa_n$ | $s_*$ | `min C_1` | `min C_1^{opt}` | `s=0.58` $(m, \Delta, \Lambda)$ | `s=0.60` $(m, \Delta)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `C7^1` | 3 | `0.10065` | — | — | `0.557` | `+9.047e-2` | `+9.047e-2` | `(3.045e-1, 0.3301, 0.2322)` | `(3.069e-1, 0.3305)` |
| `C7^2` | 10 | `0.04797` | `0.6703` | `2.4040` | `0.566` | `+3.529e-3` | `+1.225e-1` | `(9.227e-2, 0.1973, 0.1647)` | `(9.326e-2, 0.1815)` |
| `C7^3` | 33 | `0.03376` | `0.6537` | `2.9248` | `0.620` | `+0.000e+0` | `+0.000e+0` | `(2.810e-2, 0.2416, 0.1872)` | `(2.862e-2, 0.2312)` |
| `C7^4` | 108 | `0.02873` | `0.6426` | `3.0502` | `0.700` | `+9.348e-4` | `+1.379e-2` | `(8.513e-3, 0.1973, 0.1647)` | `(8.697e-3, 0.1815)` |
| `C7^5` | 367 | `0.01819` | `0.5892` | `1.8816` | `0.600` | `+0.000e+0` | `+0.000e+0` | `(2.592e-3, 0.2239, 0.1782)` | `(2.647e-3, 0.0446)` |
| `C7^6` | 1,120 | `0.02908` | `0.6100` | `1.8911` | `0.620` | `+4.136e-3` | `+6.995e-2` | `(7.854e-4, 0.1973, 0.1647)` | `(8.110e-4, 0.1815)` |
| `C7^7` | 3,686 | `0.02608` | `0.5924` | `1.4366` | `0.700` | `+0.000e+0` | `+0.000e+0` | `(2.392e-4, 0.2163, 0.1743)` | `(2.468e-4, 0.0836)` |
| `C7^8` | 12,143 | `0.02370` | `0.6367` | **`3.4478`** | `0.700` | `+0.000e+0` | `+0.000e+0` | `(7.247e-5, 0.1973, 0.1647)` | `(7.564e-5, 0.1815)` |

- **Exact `m49b` fixes:** `C_7^4@1.0 = 0.009259259259 = 1/108` (fixed `I_10^2` saddle), `C_7^5@0.56 = 0.0025103` (beat `0.002518`), `C_7^6@{0.56,0.58,0.60} = {0.0007576, 0.0007854, 0.0008110}` (beat all `3`). *(Honest note: `C_7^3@0.60` got `0.0286235` vs `m49b`'s `0.028606` and `W6_B3 p* = 0.0284386`, which was not seeded.)* `C_5^3_def` baseline: `eps_n = 0.0372, s_half = 0.7154, kappa_n = 2.6192`.
- **Product submultiplicativity:** `m_n(s) <= m_a(s) * m_b(s)` holds strictly for **all** `a + b = n`.

### 2. Part 50-A2 — `M-T4-1` Anisotropic Staircase `B_n^{0.5}(s_0)` (`ineq_ok = True` across all `30/30` pairs)

| Graph | `s_0 = 0.560` | `s_0 = 0.570` | `s_0 = 0.580` | `s_0 = 0.600` |
| :--- | ---: | ---: | ---: | ---: |
| `C7^2` | `0.1738` | `0.1669` | `0.1602` | `0.1452` |
| `C7^3` | `0.1279` | `0.1462` | `0.1173` | `0.1088` |
| `C7^4` | `0.1360` | `0.1513` | `0.1231` | `0.1131` |
| `C7^5` | `0.1154` | `0.1192` | `0.1012` | `0.0640` |
| `C7^6` | `0.1211` | `0.1549` | `0.1093` | `0.0845` |
| `C7^7` | `0.0929` | `0.0978` | **`0.0839`** | `0.0637` |

### 3. Part 50-B — Exact `W_B0_frac`, Repaired `Chunk 23` (`I_1118` vs `I_1120`), & `ext_1`

| Witness | $M$ | `W_B0_frac` (sw?) | `np2_rel` | `R_B0` | `gamma_tilt` (`<=0.72511`) | `ext_1` |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| `C7^1_I3` | 3 | `0.6667` (ok) | `0.2226` | `0.7396` | `0.68778` | `2` |
| `C7^2_I10` | 10 | `0.4863` (ok) | `0.2029` | `0.7813` | `0.68125` | `4` |
| `C7^3_I33` | 33 | `0.4050` (ok) | `0.2106` | `0.8125` | `0.68246` | `0` |
| `C7^4_I108` | 108 | `0.3668` (ok) | `0.2168` | `0.8427` | `0.67955` | `6` |
| `C7^5_I367` | 367 | `0.2752` (ok) | `0.2109` | `0.8711` | `0.68362` | `7` |
| `C7^6_I1118` | 1,118 | `0.3665` (ok) | `0.1908` | `0.8949` | `0.67347` | `219` |
| `C7^6_I1120` | 1,120 | `0.3634` (ok) | `0.1897` | `0.8954` | `0.67312` | `238` |
| `C7^7_I3686` | 3,686 | `0.3190` (ok) | **`0.1361`** | **`0.9534`** | `0.66420` | `1,261` |
| `C7^8_I12143` | 12,143 | `0.2946` (ok) | **`0.1063`** | **`0.9718`** | `0.66304` | `2,194` |

*(Note: `|eps_lov - beta_2| < 1e-11` across all 9 witnesses. `ext_1` on `I_1..I_5` is `[2, 4, 0, 6, 7]`. Final `part_50b` `gamma_tilt` formula was fixed post-`IndexError` in Python using the exact identity `ln(2) + ln(W_B0_frac / fac)/n`; `m50_conv12_falsifier_wick.py` carries the exact same fix.)*

## Files & Independent Verification

- Script: [`m50_conv12_falsifier_wick.py`](m50_conv12_falsifier_wick.py) (`12,272` AST nodes, `0` viol)
- Output: [`m50_out.json`](m50_out.json) (`149 KB`)
- Independent verifier: [`checks/verify_move50.py`](checks/verify_move50.py) (zero shared code, pure stdlib, local 1t `-B -W error`): **`23/23 PASS, 0 FAIL`** (`2` files, `14,916` AST nodes, `0` violations).

## Closing Summary & Move 51 Routing

- **Corridor unchanged:** `3.258840066218353 <= Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain open).
- **Exact Move 51 routing triggered by Move 50's binary verdicts:**
  1. **`51-C` (`Open Lemma T4-1` proof sprint — triggered by `ADVANCE_51C_OPEN_LEMMA_T41`):** Target the exact `n-k` $u_1$-face coupling keeping `bar_mu ~ 0.163` and `B_n^{0.5}(0.58) >= 0.0839` across `C_7^{2..7}`.
  2. **`51-B` (`S4-PIVOT-2` — triggered by `z = -106.64 / -95.73`):** Test nonlinear chiral `S_add`-avoiding foliations on `Z_7^3, Z_7^4` alongside **`51-A` (`S4-PIVOT-1`)** layer-twisted non-$H$-fibered substitution JSR.
  3. **Closed:** Naive `T1-RII` (`CLOSE_NAIVE_T1_RII`: `np2` fell to `0.1063 < 0.15`).
