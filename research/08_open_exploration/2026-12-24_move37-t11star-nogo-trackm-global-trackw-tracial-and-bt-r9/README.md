# Move 37 — `Thm T1-1*-NoGo`, Global Track M `Psi_{d,k}` & Log-Rate `tau`, `Track W × B49` Fixed-Type `NPA-2` & `r = 8, 9` `BT` `rt_Dir*(LP)`

| Field | Value |
| :--- | :--- |
| Status | **closed** (**`PASS 43/43, 0 FAIL`**, zero-shared-code [`checks/verify_move37.py`](checks/verify_move37.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Builds on | [`Move 34`](../2026-12-24_move34-s1-s6-spectral-bernstein-nd-defect-trackm-pinf/README.md) · [`Move 35`](../2026-12-24_move35-h9pow4-wedderburn-c7-hyperplanes-and-bt-rtdir-lp/README.md) · [`Move 36`](../2026-12-24_move36-keyed-blowups-qh3-and-trackw-c5pstar/README.md) |
| Scope | `H_9/H_12` (`37A`) · `Unrestricted Theta < vartheta` Track M (`37B`) · `Track W / S6 × B49` (`37C`) · `Theta_lin(C_7)` (`37D`) |

---

## Summary (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`)

### `37A` — Universal **`Thm T1-1*-NoGo`** & `H_9^k` Schrijver Scaling (`297.7 s`)
- **Cauchy–Schwarz / PSD No-Go (`min max_i(Y_1[i,i], W_1[i,i] + sum_j a_ij) >= vt(G)`):** verified across all 4 benchmark graphs (both `Y_1[E] >= 0` and `W_1[E] >= |Y_1[E]|` variants):

| Graph | `vt(G)` | `vt'(G)` | `R*` (`Thm T1-1*`) | `R* - vt` | `CS_ok` | `vt'(G^2)^{1/2}` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`H_9`** | `3.31353864` | `3.30851853` | `3.31353867` | **`+3.26e-08`** | `True` | **`3.30865129`** |
| **`H_12b`** | `3.31408770` | `3.31093045` | `3.31472359` | **`+6.36e-04`** (overshoots to `vt(H_12)`!) | `True` | `3.31107229` |
| **`H_12`** | `3.31472349` | `3.31093043` | `3.31472357` | **`+7.49e-08`** | `True` | `3.31108981` |
| **`C_7`** | `3.31766721` | `3.31766721` | `3.31766723` | **`+2.03e-08`** | `True` | — |

- **Exact `O(1/k)` collapse of `Thm T1-1*` on `H_9`:** `k * (root - vt(H_9))` locks to **`-0.0229`** across `k = 50, 100, 200` (`k=2: 3.308928`, `k=4: 3.309604`, `k=10: 3.311387`, `k=30: 3.312733`, `k=50: 3.313081`, `k=100: 3.313309`, `k=200: 3.313424`).
- **All-$k$ primal baseline (`M_2 = (X_0^{\otimes 2} + V_{\text{raw}}^{\otimes 2})/2`):** valid (`PSD`, `>= 0`, `edge = 0`), with `V_raw_ratio = 3.229381 <= vt'(H_9) = 3.308519` and `M_2^{1/2} = 3.268946` (`H_9`, `H_12b`, `H_12` all stay strictly below `vt'(G)`).

### `37B` — Global Track M `Psi_{d,k}(C_7)` & Proper Log-Rate `tau_{d,k}^{log}` (`178.85 s`, 20 workers pure-FFT)
- Fixed Move 34C's local-minimum catch by seeding monotone-restarted pure-FFT FISTA with exact Lean sets `I_10..I_1109`, products, perturbations, and 8–32 random starts.
- All 5 Lean `E_{d,k}(I_d) = 0` checks (`<= 2.00e-15`) and the `C_5^4` keyed-flat control (`<= 8.88e-16`) passed.
- **Global `Psi_{d,k}(C_7)` across all 20 `(d,k)` pairs (`d = 2..6, k = 1..d`; all `>= alpha_Lean`):**
  - `k = 1`: `(2,1) = 10.3177` (exact `7 + vt_7`), **`(3,1) = 34.7749`** (beats Stage 26 `Thm U20-2` `34.2248`), `(4,1) = 115.6847`, `(5,1) = 381.9534` (`log_tot_rt = 0.010202`), **`(6,1) = 1,258.1080`** (`log_tot_rt = 0.009701`, strictly above `I_1109` and `367 × vt_7 = 1,217.5839`!).
  - `d = 6` (`theta = k/6 -> log_psi_rt` vs `ln vt_7 = 1.199262`): `k=1: 1.189561`, `k=2: 1.183948` (`1,216.44`), **`k=3: 1.182382` (`1,205.07`, `exp = 3.26214`)**, `k=4: 1.171665` (`1,130.02`), `k=5: 1.168663` (`1,109.85`), `k=6: 1.168536` (`1,109.00`).
  - Log-rate Pareto frontier `tau_{d,k}^{log}(eta)` decays cleanly with `eta` (e.g., `(6,3)`: `eta=0.001 -> log_tot=0.072655`, `eta=0.005 -> 0.050107`, `eta=0.010 -> 0.025936`, `eta=0.015 -> 0.017093`, `eta=0.01789 -> 0.016880`).

### `37C` — `Track W` `TH(C_5bar)`-Face `P_inf^{stat}` & `B49` 3-Color Tracial `NPA-2` (`119.23 s`)
- **Part 1 (`TH(C_5bar)`-face Markov):** `lambda = 1.2135175165` (`rank_Y = 3`, `r_b0 = 2`, NOT `TH(C_5) = 2.022588`). `T = I` violates `B_0(2)` (`0.0244`), and **`0/48`** stationary `5×5` Markov chains achieved `B_0(2) = 0` or `B_0(2)+B_0(3) = 0`.
- **Part 2 (`Track W × B49` fixed-type graphs `C_5^n[T_P]`):**

| Graph | `N` | `alpha` | `vt` | `vt'` | `marton^n` | `alpha_qc` (`B49`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C_7^2` ctrl** | `49` | `10` | `11.006916` | `11.006916` | — | **`10`** (`10.317151`; `k=11` refuted) |
| `C_5^5[(2,2,1,0,0)]` | `30` | `5` | `5.000000` | `5.000000` | `6.7500` | **`5`** (`squeezed_by_vt`) |
| `C_5^5[(2,1,1,1,0)]` | `60` | `10` | `10.000000` | `10.000000` | `28.9352` | **`10`** (`squeezed_by_vt`) |
| **`C_5^5[(1,1,1,1,1)]`** | `120` | `25` | **`30.000001`** | **`29.001813`** | `55.9017` | `k=26..30` feas (`SCS eps=1e-4` margin `+2e-5..+5e-5`) |
| `C_5^6[(2,2,1,1,0)]` | `180` | `15` | `15.000000` | `15.000000` | `45.5625` | **`15`** (`squeezed_by_vt`) |
| `C_5^6[(2,1,1,1,1)]` | `360` | `45` | `45.000000` | `45.000001` | `108.0000` | **`45`** (`squeezed_by_vt`) |

### `37D` — `Theta_lin(C_7)` Adaptive Pure-`rFFT` PDHG: Tight `r = 8`, `B_3/B_4` Scans & `r = 9` (`2,978.92 s`)
- Benchmarked real-half `rfftn`/`irfftn` on `7^8`: `fw=1` (`0.234s/iter`) wins aggregate throughput across 20 concurrent workers (`2×` faster than `4×8`). Anchor `r = 4` `S41_11_ORIG`: `[0.979294, 0.981462]` in `0.22 s` (exact `HiGHS = 0.980132`).
- **Tightened `r = 8` brackets (`2,500` iters):**
  - `S41_11_ORIG_x2_r8`: **`[0.980999, 0.982510]`** (`gap = 0.3972`, vs M35C `1.310`)
  - `T4_R2MIN_Bstar_r8`: **`[0.979534, 0.980607]`** (`gap = 0.2786`, vs `1.282`)
  - `T2_S41_B4_dense_r8`: **`[0.983689, 0.986750]`** (`gap = 0.8245`, vs `2.470`)
  - **`T2_S41_B4_diag_r8`**: **`[0.985507, 0.987848]`** (`gap = 0.6372`, vs `1.952`; **`+0.005375`** above `S41_11_ORIG` and **`+0.002997`** above `S41_11_ORIG_x2_r8`!)
- **Top `1,000`-iter `B_4` scan (`r = 8`):** **`T2_S41_anti_1111_r8` `[0.983878, 0.991755]`** edged `diag_1111` (`[0.983455, 0.990358]`).
- **Top `r = 6` `B_3` scan:** **`T2_R3MIN_B3_rank1_r6` `[0.971135, 0.972833]`** (`dense_c`: `[0.970784, 0.972204]`, `shift1`: `[0.968589, 0.969414]`).
- **First sequential `r = 9` (`N = 7^9 = 40,353,607`, `workers=16`, `250` iters, `291.98 s`):** `T3_R3MIN_B3_rank1_r9` **`[0.962727, 1.157434]`** (`gap = 177.3174`).

## Artifacts & Verification
- Scripts: [`move37a_t11star_nogo_and_h9_primal_wick.py`](move37a_t11star_nogo_and_h9_primal_wick.py) · [`move37b_trackm_global_lograte_wick.py`](move37b_trackm_global_lograte_wick.py) · [`move37c_trackw_th_face_and_b49_tracial_wick.py`](move37c_trackw_th_face_and_b49_tracial_wick.py) · [`move37d_bt_r8_tight_and_r9_fft_pdhg_wick.py`](move37d_bt_r8_tight_and_r9_fft_pdhg_wick.py)
- Outputs: `move37{a,b,c,d}_*_out.json`
- Independent verifier: [`checks/verify_move37.py`](checks/verify_move37.py) (**`43/43 PASS, 0 FAIL`**)
