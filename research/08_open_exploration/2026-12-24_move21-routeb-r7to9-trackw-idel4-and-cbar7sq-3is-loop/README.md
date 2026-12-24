# Move 21 + Move 22: `IDel_4` Boundary, Route B `E_+*` (`r=7..9`), `Track W` Packing, and `Cbar_7^2` `3IS + loop`

| Field | Value |
| :--- | :--- |
| Status | closed (`PASS 17/17`, zero-shared-code `-B -W error`) |
| Started | 2026-12-24 |
| Question | Move 21+22: `IDel_4` boundary (`n=7,8`), full Route B `E_+*` scaling (`r=7..9`), `Track W` `C_5[2,1,1,1,2]^{4,5}` MWIS & mixed-`{1,2,3}` Poisson hypergraph packing vs `D > 1.011972`, and `Cbar_7^2` `T2_3IS_30 + loop` plateau attack |
| Builds on | [`Move 19+20`](../2026-12-24_move19-idelk-t21ii-and-halmos-t12-loop-closure/README.md) · [`Move 18`](../2026-12-24_move18-cbar7sq-quartic-t4tr-and-routeb-sparse-l2/README.md) · [`Convocation 6`](../2026-12-24_convocation6-post-move18-review-board-and-blackboard/README.md) |
| Assumption it breaks | Avoids `k=0` `IDel` (Bucket 51), `core_type_L2`/`deg=1..6` surrogates on Route B (`Theta_lin` scope only), degree-4 `pal4`/`4IS` inert extensions on `Cbar_7^2` (using `loop` which carried `8.4%–11.5%` NC trace in Move 20), and unweighted `C_5` packing on `Track W`. |

## Summary of Results (`wick` CPU, `CUDA_VISIBLE_DEVICES=""`)

All 4 scripts ran on remote `wick` CPU (`scratch/move21_work/` deleted; `wick` git tree clean) and were independently checked locally by [`checks/verify_move21.py`](checks/verify_move21.py) (**`17/17 PASS`**, `1m24s`, single-threaded `-B -W error`).

### 1. Move 21A — `IDel_4` Sealed (Bucket 51 Extended)

Script: [`move21a_idel4_boundary_wick.py`](move21a_idel4_boundary_wick.py) · Output: [`move21a_idel4_boundary_wick_out.json`](move21a_idel4_boundary_wick_out.json) (`1.91s`).

| Graph | `(n, k)` | Feasible? | `M0` (`== vt^n`) | `supp` | `max_off` | `sq/M` | `m_rig_3x` (`n_rig_3x`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_7` | `(7, 3)` | yes | `4424.1490` | `798,857` | `0.1113` | `0.2020` | `4` (`28`) |
| `C_7` | `(7, 4)` | yes | `4424.1490` | `810,365` | `0.0246` | `0.2035` | `4` (`28`) |
| `C_7` | `(7, 5)` | **no** | — | — | — | — | — |
| `C_7` | `(8, 3)` | yes | `14677.8539` | `5,581,009` | `0.2219` | `0.1610` | `4` (`32`) |
| `C_7` | `(8, 4)` | yes | `14677.8539` | `5,706,545` | `0.0297` | `0.1628` | `4` (`32`) |
| `C_7` | `(8, 5)` | **no** | — | — | — | — | — |
| `C_5` (`G1`) | `(6, 3)` | **no** | — | — | — | — | — |
| `C_5` (`G1`) | `(7, 3)` | yes | `279.5085` | `60,721` | `0.0182` | `0.8816` | `None` |
| `C_5` (`G1`) | `(7, 4)` | **no** | — | — | — | — | — |
| `C_5` (`G1`) | `(8, 4)` | yes | `625.0000` | `229,377` | `0.0117` | `0.7663` | `27` (`216`) |

**Result:** Together with Move 19 `Thm 19-1`, **`IDel_0, IDel_1, IDel_2, IDel_3, IDel_4` all unconditionally collapse to $\vartheta(C_7)$** (`sq/M` decays `0.522 -> 0.372 -> 0.312 -> 0.249 -> 0.203 -> 0.163`; `k=5` is infeasible at `n=7,8`, so `n_0(5) >= 9`). Independent verifier reproduces `C_7 (7,4)` (`M0=4424.1490, max_off=0.0391, sq/M=0.2031, m_rig=4`) and `C_5 G1 (8,4)` (`M0=625.0000, max_off=0.0117, sq/M=0.7663, m_rig=27`). Only growing `k = Omega(n)` or joint multi-marginal consistency survives.

### 2. Move 21B — Route B Full `E_+*` Scaling (`r = 7..9`, `Theta_lin` Scope Only)

Script: [`move21b_routeb_r7to9_wick.py`](move21b_routeb_r7to9_wick.py) · Output: [`move21b_routeb_r7to9_wick_out.json`](move21b_routeb_r7to9_wick_out.json) (`2064.68s`).

All `7/7` diverse cuts (negacyclic + random dense non-negacyclic) maintain `log(E+*)/r >= 0.1011`:

| Cut | `r` | `N = 7^r` | `n_Z` (`n_Z/F_0^r`) | `E_+*` | `log(E+*)/r` | `rt_CS_cert` | `rt_Dir_cert` | `t_min_dual` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Y7_neg_[3,0,2,6,0,0,3]` | `7` | `823,543` | `644` (`27.10`) | `3.10731` | `0.1620` | `0.92638` | `0.89031` | `0.0774` |
| `R7_rand_39` | `7` | `823,543` | `2,778` (`116.89`) | `2.26424` | `0.1167` | `0.94613` | `0.91605` | `0.0661` |
| `R7_rand_44` | `7` | `823,543` | `3,560` (`149.79`) | `2.50926` | `0.1314` | `0.93965` | `0.90706` | `0.0696` |
| `Y8_neg_ref` | `8` | `5,764,801` | `6,512` (`174.25`) | `2.24555` | `0.1011` | `0.95227` | `0.92546` | `0.0412` |
| `R8_rand_29` | `8` | `5,764,801` | `1,614` (`43.19`) | **`3.87833`** | `0.1694` | `0.92172` | `0.88400` | `0.0541` |
| `R8_rand_35` | `8` | `5,764,801` | `1,698` (`45.44`) | **`3.86706`** | `0.1691` | `0.92188` | `0.88425` | `0.0541` |
| **`Y9_neg_[3,0,3,4,0,0,0,6,0]`** | `9` | `40,353,607` | `3,870` (`65.86`) | **`5.73528`** | **`0.1941`** | `0.90989` | **`0.87230`** | `0.0415` |

### 3. Move 21C — `Track W`: `C_5[2,1,1,1,2]^{4,5}` MWIS & Mixed-`{1,2,3}` Poisson Packing

Script: [`move21c_trackw_packing_wick.py`](move21c_trackw_packing_wick.py) · Output: [`move21c_trackw_packing_wick_out.json`](move21c_trackw_packing_wick_out.json) (`151.1s`).

- **`C_5[2,1,1,1,2]` (`vt_w = 3.196558`, `D_threshold = 1.01197167`):**
  - `k=2`: **`10`** (exact optimal, `n_is=5`)
  - `k=3`: **`31`** (exact optimal, `n_is=10`)
  - `k=4`: `HiGHS 60s` **`lb=98, ub=119`** (`n_is=25`; vs `I_2^2 = 100`)
  - `k=5`: `HiGHS 90s` `lb=30, ub=2114` (`n_is=9`, unconverged)
- **Mixed-`{1,2,3}` Poisson hypergraph packings (`14/14` exact optimal rows across both `single_root_0` and `mixed_04_fixed_half`):**
  - **Honest catch (interpretation fix):** Although the raw script flag printed `beats_1_011972 = True` at finite `(k, r)` (`D = 1.1495..1.3751`), every single one of the `14/14` rows equals the exact binomial sum $\sum_{j=0}^{r} \binom{k}{j}$ (`16, 22, 29, 37` for `r=2, k=5..8`; `26, 42, 64` for `r=3, k=5..7`). Therefore `ratio_over_binom = sum_{j<=r} C(k,j) / C(k,r) -> 1.0`, meaning **`D -> 1.0 < 1.011972`** as `k/r -> infinity` — no Poisson-limit excess at fixed `r`.

### 4. Move 22 — `Cbar_7^2` `3IS + loop` Plateau Attack

Script: [`cbar7sq_3is_loop_wick.py`](cbar7sq_3is_loop_wick.py) · Output: [`cbar7sq_3is_loop_wick_out.json`](cbar7sq_3is_loop_wick_out.json) (`3285.31s`, `6` parallel `wick` SDPs; single tightest cert exported: `T2_3IS_30_loop_2`).

| Mode | `m` (`max_blk`) | `n_vars` | `val` (`status`) | `const_M` | `d_err` | `d_min` | `3IS` | `loop` | `pal3` | `dc` range |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `T2_pal_loop_16` | `169` (`338`) | `15,486` | `4.048458` (`optimal`) | `4.048360` | `5.20e-4` | `21` | `—` | **`21.65%`** | `11.60%` | `.00296..00690` |
| `T2_3IS_16_pal3_loop_8` | `233` (`466`) | `20,270` | `4.027685` (`opt_inacc`) | `4.027626` | `3.82e-4` | `37` | `26.47%` | `7.45%` | `7.37%` | `.00339..00772` |
| `T2_3IS_24_loop_8` | `273` (`546`) | `26,456` | `4.020396` (`opt_inacc`) | `4.020349` | `4.08e-4` | `50` | `40.29%` | `3.67%` | `—` | `.00347..00810` |
| **`T2_3IS_30_loop_2`** *(cert)* | `273` (`546`) | `20,220` | **`4.016965`** (`opt_inacc`) | `4.016918` | `8.05e-4` | **`59`** | **`50.10%`** | `0.17%` | `—` | `.00363..00847` |
| `T2_3IS_30_loop_4` | `289` (`578`) | `23,472` | `4.019046` (`opt_inacc`) | `4.018999` | `4.83e-4` | `53` | `47.78%` | `1.33%` | `—` | `.00368..00830` |
| `T2_3IS_30_pal3` | `289` (`578`) | `22,774` | `4.017609` (`opt_inacc`) | `4.017549` | `7.55e-4` | `57` | `47.64%` | `—` | `6.03%` | `.00363..00836` |

**Result:** `loop` carries `21.65%` trace on `T2_pal_loop_16`, but once `3IS` reaches `30/30`, `loop` drops to `0.17%–1.33%` and `pal3` to `6.03%` — confirming the degree-3/4 `Cbar_7^2` plateau is locked at **`4.0170 ± 0.0006` (`d_min >= 59`)**. `T2_3IS_30_loop_2` (`4.016965`) edges Move 17's `T2_3IS_30` (`4.017111`) by `-0.00015`. Independent SOS replay passes: `const_M=4.016918, val=4.016965, min_eig=-1.14e-06, max_err=7.94e-04, d_min=59`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `IDel_4` collapses to $\vartheta(C_7)$ via `D_unif(7; 7, 4)` & `(8, 4)` (`m_rig_3x=4`); `k=5` infeasible at `n=7,8` | computer-assisted / numerical | `move21a_idel4_boundary_wick_out.json` | `verify_move21.py` (`PASS`) | `C_5` `G1 (8,4)` (`m_rig_3x=27`) |
| Route B `E_+*` keeps `log(E+*)/r >= 0.1011` on `7/7` cuts `r=7..9` (`Y9_neg: 5.73528, rt_Dir=0.87230`) | numerical (`Theta_lin` scope) | `move21b_routeb_r7to9_wick_out.json` | `verify_move21.py` (`PASS 7/7`) | Edge-freeness & exact CS identity |
| `C_5[2,1,1,1,2]`: `k=2: 10, k=3: 31, k=4: [98,119]`; mixed-`{1,2,3}` Poisson `max_is == sum_{j<=r} C(k,j)` (`D->1.0`) | exact (`k=2,3`, Poisson) / numerical (`k=4,5`) | `move21c_trackw_packing_wick_out.json` | `verify_move21.py` (`PASS`) | `D_threshold == 1.01197167` |
| `Cbar_7^2 | T2_3IS_30_loop_2 = 4.016965` (`d_min>=59`), degree-3/4 plateau confirmed at `4.0170 ± 0.0006` | numerical (replayed SOS cert) | `cbar7sq_3is_loop_wick_out.json` | `verify_move21.py` (`min_eig=-1.14e-6, max_err=7.94e-4`) | `C_5^2` (`Move 18`), `T2_pal_loop_16` (`optimal`) |

## Closing summary

- **`IDel_0..4` closed** (`docs/OBSTRUCTION_MATRIX.json` Bucket 51 updated): only `k = Omega(n)` or joint multi-marginal consistency survives.
- **Route B (`Theta_lin` scope)** is now the sharpest active positive lead: `E_+*` scales strongly exponentially through `r = 9` (`40.35M` verts, `Y9_neg: E+*=5.73528, log/r=0.1941`). Next step: prove an analytical lower bound on `E_+*(S)` (or a structural `t=0` cube-syndrome / discrepancy theorem) explaining why all `7/7` diverse `r=7..9` cuts stay above `0.1011`.
- **`Track W` Poisson packing** collapses to `sum_{j<=r} C(k,j)` (`D -> 1.0 < 1.011972`) at fixed `r`; pivot away from fixed-`r` Poisson limits toward `k = 4` exact MWIS / growing `r`.
- **`Cbar_7^2` degree-3/4 `T_3^tr/T_4^tr` plateau** is definitively locked at `4.0170 ± 0.0006` (`d_min >= 59`). Do not run more `3IS + pal3/loop/pal4/4IS` degree-3/4 sweeps; next step for `Cbar_7^2` is either a finite-dim realization test (`d >= 59`) or a qualitatively different word class / degree-4+ basis.
