# Move 24 — Route B Exhaustive `BT4` & Nested Block-Triangular Towers (`r = 4, 6, 8`), Closed-Form `p_2*`, Orbit-Reduced Exact `HiGHS_FW` (`n = 2..8`), and Theorem 24-1 (`IDel_k^joint` Collapse)

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 54/54`, zero-shared-code `-B -W error`) |
| Started | 2026-12-24 |
| Question | Move 24: Exhaustive `BT4` & nested block-triangular towers (`r = 4, 6, 8`), exact closed-form `p_2*`, `G_n^neg / S_n / B_n` exact `HiGHS_FW` on `u_1`-face (`n = 2..8`), and Theorem 24-1 global joint `IDel_k^joint` collapse (`k = 1..7`) |
| Builds on | [`Move 23`](../2026-12-24_move23-allk-idel-boundary-fw-lambda-u1face-and-routeb-structure/README.md) · `Stage 31` block-triangular adversary |
| Assumption it breaks | Exhaustively sweeps `B` in `[[A, B], [0, A]]` instead of random sampling (Route B, `Theta_lin` scope); lifts per-subset `IDel_k` to global Sherali-Adams `IDel_k^joint` (Bucket 51); breaks out of full-grid `N = 2,401` LP bottleneck using exact `G_n^neg / S_n / B_n` orbit-reduced `HiGHS_FW` (`S1`). |

## Summary of Results (`wick` CPU, `CUDA_VISIBLE_DEVICES=""`)

Verified independently locally by [`checks/verify_move24.py`](checks/verify_move24.py) (**`54/54 PASS`**, single-threaded `-B -W error`). Remote `wick:/home/callard/shannon/scratch/move24_work/` deleted and `wick` git tree clean.

---

### 1. Track 24A — Route B (`Theta_lin` Scope ONLY): Exhaustive `BT4` & Nested Towers (`r = 4, 6, 8`)

Script: [`move24a_routeb_bt_towers_wick.py`](move24a_routeb_bt_towers_wick.py) · Output: [`move24a_routeb_bt_towers_wick_out.json`](move24a_routeb_bt_towers_wick_out.json) (`55.1 KB`, `1157.56s`).

- **Exhaustive `BT4` census (ALL `7^4 = 2,401` off-diagonal `2×2` blocks `B` mod 7 — `2,401/2,401` edge-free & `|Z| > 0`):**
  - `[[R2_MIN, B], [0, R2_MIN]]` (`2.93s`): `E_+*` `min = 1.12219`, `p5 = 1.12728`, `med = 1.13862`, `max = 1.24737` (direct sum `B = 0` is the global max!). Global worst: **`B* = [[1, 0], [5, 0]]`** (`rt_Dir = 0.97990`, `log/r = 0.0288`).
  - `[[M_H5, B], [0, M_H5]]` (`3.46s`): `E_+*` `min = 1.20411`, `p5 = 1.20817`, `med = 1.24840`, `max = 1.44271` (`B = 0` global max!). Global worst: `B = [[6, 2], [6, 2]]` (`rt_Dir = 0.96981`).
  - **Regional `h*` anatomy on `BT4_r2min_best`:** `R1_E2 = 0.0097` (**crushed from `30.7% -> 0.97%`!**), `R2_E2 = 0.3153`, `R3_E2 = 0.6750` — explaining why off-diagonal coupling drives `E_+*` strictly below direct sum.
- **Nested towers at `r = 6` (`FISTA_FFT`, `260` iters):**
  - `T6_3blk_Bstar_B13_0` (`3`-block `R2_MIN` with `B12=B23=B*, B13=0`): `n_Z = 21,486`, **`E_+* = 1.11011`**, `log/r = 0.0174`, **`rt_Dir = 0.98691`**.
  - `BT6_r3min` (`24` samples: `12` sparse + `12` dense): `min = 1.09083` (`BT6_r3min_sp_8`, **`log/r = 0.0145`, `rt_Dir = 0.98905`**), `med = 1.16129`, `max = 1.18995`.
- **`r = 8` nested towers (`FISTA_FFT`, `150` iters — honest dual-convergence note):**

| Instance (`r`) | `n_Z` | Primal `E_+*` | `log(E+*)/r` | `rt_CS_primal` | `rt_Dir_cert` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `S41_11_ORIG_r4` (`4`, `CLARABEL`) | `260` | `1.06046` | `0.0147` | `0.99390` | `0.98847` |
| `S41_11_ORIG_x2` (`8`, `FISTA 150`) | `1,180,920` | `1.10664` | `0.0127` | `0.99390` | `0.99066`* |
| `BT8_nested_BT4star_0` (`8`) | `1,106,088` | `1.13461` | `0.0158` | `0.99364` | `0.99912`* |
| `BT8_nested_BT4star_1` (`8`) | `1,098,496` | `1.12750` | `0.0150` | `0.99369` | `1.00183`* |
| `T8_4blk_Bstar_zero` (`8`) | `1,106,976` | `1.11801` | `0.0139` | `0.99378` | `1.00185`* |
| `T8_4blk_Bstar_rand_1` (`8`) | `1,094,376` | `1.12801` | `0.0151` | `0.99369` | `1.00110`* |
| `BT8_S41_ORIG_0` (`8`) | `736,768` | `1.10669` | `0.0127` | `0.99390` | `1.00749`* |
| `BT8_S41_ORIG_1` (`8`) | `744,348` | **`1.10096`** | **`0.0120`** | `0.99395` | `1.01350`* |

*\*Honest convergence note:* Exact direct-sum multiplicativity implies `S41_11_ORIG_x2` has true `rt_Dir = 0.98847`; the `+0.0022` gap (and `rt_Dir_cert > 1.0` on the 5 `BT8` runs) reflects incomplete FISTA dual convergence at `150` iters on `0.74M–1.18M` `n_Z` (not proved `rt_Dir > 1.0`). Primal `E_+*` (`BT8_S41_ORIG_1 = 1.10096`, `log/r = 0.0120`) is already slightly below `S41_11_ORIG_x2 = 1.10664`.

---

### 2. Track 24B — Theorem 24-1 (`IDel_k^joint`), Closed-Form `p_2*`, & Orbit-Reduced Exact `HiGHS_FW`

Script: [`move24b_s1_p2star_sym_and_joint_idel_wick.py`](move24b_s1_p2star_sym_and_joint_idel_wick.py) · Output: [`move24b_s1_p2star_sym_and_joint_idel_wick_out.json`](move24b_s1_p2star_sym_and_joint_idel_wick_out.json) (`186.9 KB`, `6.53s`).

#### 2.1 Theorem 24-1 — Global Joint Multi-Marginal `IDel_k^joint` (Sherali-Adams Level `k`) Collapses for `k = 1..7`
Using Move 23A's tight `D_unif(q; n_0, k)` kernels and the exact global L1 union bound $\bigl(\sum_{j=1}^k \binom{n}{j}(q-1)^j\bigr)\sqrt{\delta_k} < 1$ (`delta_k = (0.05 M_m + err3)/M_m^2`), a **single globally positive probability distribution** $p \in \Delta(\mathbb{Z}_q^n)$ simultaneously matches **all** $\binom{n}{k}$ $k$-marginals:

| Graph | `(n_0, k)` | `m_sub` (`n_sub`) | `m_joint` (`n_joint`) | Global `L1` excess `< 1.0` |
| :--- | :---: | :---: | :---: | :---: |
| `C_7` | `(2, 1)` | `12` (`24`) | `12` (`24`) | `0.0000` |
| `C_7` | `(4, 2)` | `8` (`32`) | `8` (`32`) | `0.0000` |
| `C_7` | `(5, 3)` | `7` (`35`) | `7` (`35`) | `0.0003` |
| `C_7` | `(7, 4)` | `5` (`35`) | `5` (`35`) | `0.0145` |
| `C_7` | `(9, 5)` | `4` (`36`) | `4` (`36`) | `0.3324` |
| `C_7` | `(10, 6)` | `4` (`40`) | `5` (`50`) | `0.0167` |
| `C_7` | `(12, 7)` | `4` (`48`) | **`5` (`60`)** | **`0.0060`** |
| `C_5` (`G1`) | `(2, 1), (4, 2), (8, 4), (12, 5)` | `15, 33, 34, 83` | `15, 33, 34, 83` (`n=30,132,272,996`) | `<= 0.0002` |

#### 2.2 Exact Closed-Form `p_2*` (`C_7^2`, `supp = 21`, `C_4`-Invariant)
Shifted by `y -> y - 1 (mod 7)`, Move 23B's optimal `p_2*` equals the exact algebraic distribution with `s = vt_7 / 49 = 1 / (7 vbar_7)`:
- `s*(2b - 1)` on `{(0,0), (±3,±3)}` (`5` pts), `s*b` on `{(1,5),(2,1),(5,6),(6,2)}` (`4` pts), `s*(1 - b + b^2)` on `{(0,±3),(±3,0)}` (`4` pts), `s*1` on `{(±1,±1)}` (`4` pts), `s*(1 + b - b^2)` on `{(2,3),(3,5),(4,2),(5,4)}` (`4` pts).
- Verified: `max_diff = 3.89e-16`, `c4_err = 0.00e+00`, `b0_err = 4.86e-17`, `Lambda_2 = 0.19403411`, `H/2 = 0.22400524`.

#### 2.3 Orbit-Reduced Exact `HiGHS_FW` on `u_1`-Face (`G_n^neg`, `S_n`, `B_n` `n = 2..8`)
- **`G_n^neg` (`C_7`):** `n=2` (`13` orbs): `0.194034 / H/2=0.224005` (`p_2*`); **`n=3` (`60` orbs): `min_H/3 = 0.098011545123` (`supp = 49`, exact `H_3` subgroup!, `Lambda_3 = 0.254749`)**; `n=4` (`301` orbs): `0.234113 / H/4=0.286328`.
- **`G_n^neg` (`C_5 G1`):** `n=2: 0 / 0`, `n=3: 0.211146 / 0.205040`, `n=4: 0.042229 / 0.053201` (`supp = 33`).
- **`S_n` (`C_7^{2,3,4}`):** `min_Lam = 0.234113` throughout; `min_H/n = 0.255342 -> 0.293549 -> 0.322338`.
- **`B_n` (`C_7^{2..8}` and `C_5^{2..8}`):** `p_1^{\otimes n}` unbeatable across ALL `n = 2..8` (`C_7: 0.234113 / 0.328376`; `C_5: 0.211146 / 0.266007`).

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Exhaustive `BT4` census (`2,401/2,401`) & `r=6,8` nested towers (`BT4_r2min min=1.12219`, `BT6_r3min_sp_8=1.09083`, `BT8_S41_ORIG_1=1.10096`) | exact (`CLARABEL` `r=4`) / numerical (`r=6,8`) | `move24a_routeb_bt_towers_wick_out.json` | `verify_move24.py` (`PASS`, `38/38` + `CLARABEL` replay) | `S41_11_ORIG` (`1.06046`) |
| **Theorem 24-1:** Global joint multi-marginal `IDel_k^joint` (Sherali-Adams level `k`) collapses to $\vartheta(C_7)$ for `k = 1..7` | computer-assisted (exact log-space bound) | `move24b_s1_p2star_sym_and_joint_idel_wick_out.json` | `verify_move24.py` (`PASS`, `C7=7, C5=4`) | `C_5 G1` (`n=30..996`) |
| Closed-form 5-value `p_2*` exact & `G_neg C_7^3 min_H == exact H_3` (`0.0980115`); `B_n` (`n=2..8`) holds `p_1^{\otimes n}` | exact (`3.89e-16`) / numerical (orbit FW) | `move24b_s1_p2star_sym_and_joint_idel_wick_out.json` | `verify_move24.py` (`PASS`, all 46 orbit replays) | `C_5 G1` `G_neg n=2 -> 0`, `B_n -> p_1^n` |

## Closing summary

- **Bucket 51 (`IDel_0..7` AND `IDel_k^joint`):** Even **global joint multi-marginal Sherali-Adams level-`k` consistency** collapses to $\vartheta(C_7)$ for all fixed `k = 1..7`! Move completely past fixed-`k` `IDel_k` relaxations.
- **Route B (`Theta_lin` scope):** Exhaustive `BT4` proved `B = 0` (direct sum) is the **maximum** `E_+*`, while `B* = [[1,0],[5,0]]` crushes `R1_E2` from `30.7% -> 0.97%`, driving `E_+*` to `1.12219` (`r=4`), `1.11011` (`r=6`), and `1.09083` (`BT6_r3min_sp_8`).
- **Next (`Move 25`):** Pivot directly to **FLT-style contradiction rigidity** on both sides — (1) `u_1`-face Rényi-2 collision floor `||p||_2^2 <= 7^{-2n/3}` & stationary shift-invariant cylinder polytope $\mathcal{P}_k^{\mathrm{stat}}$; (2) Vrana asymptotic-spectrum $\Delta(\mathcal{G})$ rigidity polytope around $C_7$ & exact clique-chain pinch hunt $H \le C_7$ beyond `H_8 = 3.301694`.
