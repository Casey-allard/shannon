# Move 66 Proof Note — Native C99 32-Core Bitwise Hyperplane Search (`C_7^4 M = 245, 294`), Exact `C_5^3` Fourier-Shell `min mu` Anatomy & Calibrated `C_7^4 Z_2` Probe

_Campaign:_ `research/08_open_exploration/2026-12-25_move66-c99-bitwise-c7n4-binary-search-and-shell-mu-z2-probe/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`, `m66a: 84.87 s`, `m66b: 166.88 s`) · _AST:_ **`15,069` nodes / `0` violations** across 3 `.py` files (zero conic SDP solvers; pure native C99 OpenMP + HiGHS LP)  
_Verifier:_ [`checks/verify_move66.py`](checks/verify_move66.py) -> **`OVERALL: PASS | passed=23 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. Branch `66-A` — Native C99 32-Core Bitwise Incremental-Counter Hyperplane Search (`84.87 s`)

Replacing HiGHS's stalled dense-root MILP (`Move 65-B`, `494k` nnz), `m66a` represents $J \subseteq \mathbb{Z}_q^n$ as `uint64_t` bitsets with exact integer residue offsets `diff_line[L][r] = cnt - M/q` and `diff_2d[b] = cnt2d - M/49` (`E_line = sum diff_line^2`, `E_2d = sum diff_2d^2`, zero floating-point ops in the delta loop, zero drift across all runs).

### 1.1 Calibration Controls (`C_5^3` & `C_7^4 M = 343`)

| Run | `M` | `hits0/32` | `E_line` | `E_2d` | `unsat` | Throughput | Time | `mu` (`gal_err`) | Structure |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `cal_c5_3_M25_cold` | `25` | **`32/32`** | **`0`** | `0` | `0/13` | `35.51M/s` | `0.02 s` | `0.41853462` (`3.5e-17`) | **Nonlinear** (`affine=False`, `40` nz freqs) |
| `cal_c5_3_M20_cold` | `20` | `0/32` | `20` | `0` | `1/13` | `65.65M/s` | `0.27 s` | — | `4*(5-4)^2+1*(0-4)^2 = 20` (`(1,1,1)` line) |
| `cal_c5_3_M15_cold` | `15` | `0/32` | `26` | `0` | `9/13` | `67.73M/s` | `0.26 s` | — | Strict floor (`Thm 64-A1`) |
| `cal_c7_4_M343_cold` | `343` | **`11/32`** | **`0`** | **`0`** | `0/272` | `5.46M/s` | `9.30 s` | `0.42961070` (`2.4e-17`) | **Nonlinear** (`affine=False`, `252` nz freqs) |
| `cal_c7_4_M343_perturb100` | `343` | **`32/32`** | **`0`** | **`0`** | `0/272` | `4.10M/s` | `0.10 s` | **`0.32257388`** (`7.7e-17`) | **Affine** `H^\perp × V_1` (`6` nz freqs) |
| `cal_c7_4_M343_oa_seed` | `343` | **`7/32`** | **`0`** | **`0`** | `0/272` | `5.76M/s` | `7.32 s` | `0.42961070` (`2.4e-17`) | **Nonlinear** (`affine=False`, `210` nz freqs) |

- **New constructive discovery:** Beyond `H^\perp × V_1` (`affine=True`, `6` nz freqs, `mu = 0.32257388`), cold C99 search discovered **two distinct nonlinear exact binary $u_1$-tight sets** at `C_7^4 M = 343` (`252` and `210` nonzero freqs, both `E_line = E_2d = 0`, `gal_err = 2.41e-17`, `mu = 0.42961070`) — as well as a nonlinear `C_5^3 M = 25` set (`40` nz freqs, `mu = 0.41853462`).

### 1.2 Main Binary Target (`C_7^4 M = 245, 294`, `390.4M` Total Swaps)

| Run | `M` | `hits0/32` | `E_line` | `E_2d` | `unsat` | Violated Line | Throughput | Time |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `main_c7_4_M245_cold` | `245` | `0/32` | **`3430`** | **`1470`** | **`1/272`** | `(0,0,0,1)` | `5.74M/s` | `16.99 s` |
| `main_c7_4_M245_oa_seed` | `245` | `0/32` | **`3430`** | **`1470`** | **`1/272`** | `(0,0,0,1)` | `5.75M/s` | `16.96 s` |
| `main_c7_4_M294_cold` | `294` | `0/32` | **`2058`** | **`882`** | **`1/272`** | `(0,0,0,1)` | `5.94M/s` | `16.42 s` |
| `main_c7_4_M294_oa_seed` | `294` | `0/32` | **`2058`** | **`882`** | **`1/272`** | `(0,0,0,1)` | `5.85M/s` | `16.68 s` |

- **Exact fiber-deletion floor identity:**
  - `M = 294 = 343 - 49`: `H^\perp × V_1` minus **1** `49`-point fiber `{x_3 = c}` gives counts `[0, 49, 49, 49, 49, 49, 49]` on `(0,0,0,1)`: `E_line = 1(0-42)^2 + 6(49-42)^2 = 2058`, `E_2d = 3(7(0-6)^2 + 42(7-6)^2) = 882`.
  - `M = 245 = 343 - 2×49`: minus **2** `49`-point fibers gives `E_line = 2(0-35)^2 + 5(49-35)^2 = 3430`, `E_2d = 3(14(0-5)^2 + 35(7-5)^2) = 1470`.
- **Every single run** (both cold random AND `OA(49k,4,7,2)`-seeded with `E_2d = 0` at `t = 0`) snapped cleanly to that exact `1/272`-violated fiber-deleted floor — directly mirroring `C_5^3 M = 20` (`E_line = 20`, `unsat = 1/13`, provably `INFEASIBLE` by `Thm 64-A1`).
- _Honest status:_ Strong heuristic evidence (`0/128` chains across `390.4M` swaps while `M = 343` hit `11/32` cold in `9.30 s`), **not** yet an exact infeasibility certificate for `M = 245, 294`.

---

## 2. Branch `66-B` — Exact `C_5^3` Fourier-Shell `min mu` Anatomy & Calibrated `C_7^4 Z_2` Probe (`166.88 s`)

### 2.1 Exact `C_5^3` 3-Shell Decomposition (`24 + 24 + 24 = 72` Galois-Good Freqs)
*(Note: `(2,2,2)` is Galois-**bad** on `C_5^3` since `2·(2,2,2) ≡ (4,4,4)` has Lee type `(1,1,1)`.)*

On $\mathcal{K}_n^{\mathrm{Gal}}$, minimizing $\mu(u)$ is **100% algebraically equivalent** to maximizing the $n_r = 1$ shell functional $W_1(u)$ (`mu_id_err <= 1.1e-16`):
$$\mu(u) \;=\; \frac{2u_1}{1 + 2u_1} \;-\; \frac{W_1(u)}{n(1 + 2u_1)^n}.$$

| Point / Problem (`C_5^3`) | `S_012` | `S_112` | `S_122` | `S_all` | `W_1` | `mu` | `\|\|u\|\|_2^2` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`I_5 × V_1`** | **`4.000000`** | `0.000000` | `0.000000` | `4.000000` | **`12.360680`** | **`0.18426213`** | `0.040000` |
| **`29/625` (`max \|\|u\|\|_2^2`)** | `1.600000` | `1.421115` | `1.778885` | **`4.800000`** | `7.658359` | `0.32445825` | **`0.046400`** |
| **FW `max S_012`** (`128` starts) | **`4.000000`** | `0.000000` | `0.000000` | `4.000000` | `12.360680` | `0.18426213` | `0.040000` |
| **FW `max S_112`** (`128` starts) | `0.800000` | **`2.494427`** | `0.705573` | `4.000000` | — | `0.33704854` | `0.040000` |
| **FW `max S_122`** (`128` starts) | `0.800000` | `0.705573` | **`2.494427`** | `4.000000` | — | `0.43890614` | `0.040000` |
| **`LP-B2(C_5^3)`** (autocorr only) | `3.000000` | **`3.000000`** | **`3.000000`** | **`9.000000`** | **`15.000000`** | **`0.10557281`** | — |

- **Exact mechanism explaining `29/625` vs `min mu`:** `29/625` boosts `S_all` from `4.0 -> 4.8` **only** by shifting `2.4` out of `S_012` into `S_112` (`1.421`) and `S_122` (`1.779`), slashing `W_1` from `12.361` down to `7.658`. Meanwhile `max S_012 === 4.000000` (`=== I_5 × V_1`), and `max S_112 = max S_122 = (8 + 2√5)/5 = 2.494427191`.
- **Exact mechanism explaining `LP-B2(C_5^3)`'s collapse:** `LP-B2` inflates `S_112 = S_122 = 3.0 > (8 + 2√5)/5`, `S_all = 9.0 > 4.8`, and `W_1 = 15.0 > 12.3607`!
- *(Honest note: single-frequency LP maxima on all 3 shells hit `max = +1.0, min = -0.809017`; `fw_max_W1` on `C_5^3` stopped at a local max `W_1 = 9.0249`, while the calibrated C99 `Z_2` optimizer found both `29/625` and global `W_1 = 12.3607`.)*

### 2.2 Calibrated C99 32-Core `Z_2`-Symmetric Probe (`C_5^3` Gate -> `C_7^4` Main)

| Task | Starts | `\|\|u\|\|_2^2` | `W_1` | `mu` | `S_all` | `gal_err` | Time | Verdict |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`cal_c5_3_z2_max_l2`** | `256` | **`0.04640000`** | `7.658359` | `0.32445825` | `4.800000` | `5.6e-17` | `3.31 s` | **CAUGHT `29/625`** |
| **`cal_c5_3_z2_max_W1`** | `256` | `0.04000000` | **`12.360680`** | **`0.18426213`** | `4.000000` | `6.9e-17` | `0.42 s` | **GLOBAL `I_5 × V_1`** |
| `LP-B2(C_7^4)` | LP | — | `16.129804` | `0.32257388` | `6.000000` | `0` | `<0.1 s` | Exact `H^\perp × V_1` |
| **`main_c7_4_z2_max_l2`** | `256` | **`0.00291545`** | `16.129804` | `0.32257388` | `6.000000` | `3.0e-15` | `74.63 s` | **HOLDS `1/343`** |
| **`main_c7_4_z2_max_W1`** | `256` | `0.00291545` | **`16.129804`** | **`0.32257388`** | `6.000000` | `3.3e-16` | `68.35 s` | **HOLDS `H^\perp × V_1`** |
| **`main_c7_4_z2_max_S0123`** | `128` | `0.00291545` | `16.129804` | `0.32257388` | `6.000000` | `3.2e-16` | `15.92 s` | **HOLDS `S_0123 = 6.0`** |

- **Closes Move 65-A's open `Z_2` caveat on `C_7^4`:** A calibrated C99 32-core `Z_2` optimizer proven to catch `29/625` on `C_5^3` (`3.31 s`) holds **`1/343`, `W_1 = 16.129804`, `S_0123 = 6.0`, `mu = 0.32257388`** across all `640` starts (`gal_err <= 3.0e-15`).

---

## 3. Next Step — Move 67 Direction
1. **Binary `C_7^4 M = 245, 294` exact certificate:** With `0/128` chains beating the exact `1/272`-violated fiber-deleted floor (`E_line = 3430 / 2058`, `E_2d = 1470 / 882`), attack `M = 245, 294` via an **exact symmetry-free SAT/CP or linear-duality/Farkas-cut infeasibility certificate** (or dual-simplex on the `294` 2D-marginal cardinality constraints + fiber-structure cuts).
2. **All-$n$ shell-ceiling proof for `W_1(u)` / `S_(0,1,...,r)`:** Test whether `max S_(0,...,r) === q - 1` holds on `C_5^4` and `C_7^5` inside $\mathcal{K}_n^{\mathrm{Gal}}$ — and whether a pure **`u >= 0` shell-bound theorem** kills `LP-B2`'s `n^{-3}` collapse (where `LP-B2` over-allocates into higher `S`-shells beyond `(8+2√5)/5`).
