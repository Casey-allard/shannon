# Move 44 — FLT Contradiction Push: `Phi_R2` No-Go & `n <= 5` `Rader-7` `Phi_Sh/Phi_flat`, Integer Fiber Multiplicity `S(x)`, and Zero-Matmul 20-Block `B_4` Wedderburn `H_9^4` `odd-F_1` Closure

| Field | Value |
| :--- | :--- |
| Status | **closed** (`PASS 26/26, 0 FAIL`, zero-shared-code zero-matmul verifier [`checks/verify_move44.py`](checks/verify_move44.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Question | Push both FLT proof-by-contradiction branches strictly zero-matmul (`AST: 4 files / 19,427 nodes / 0 violations`; `[EXT-CONIC]` calls labeled): **(A)** certify the universal `Phi_R2(eta)` spike No-Go and compute the first `n <= 5` `Rader-7/5` curves for true Shannon `Phi_Sh(eta)` & flatness-capped `Phi_flat(eta)`; **(B)** test the exact integer projected fiber-multiplicity obstruction `S(x)` across `I_10..I_12143` vs `C_5` controls; **(C)** build Move 35A's `20`-block `B_4` Wedderburn basis for `H_9^4` (`6,561v`) purely zero-matmul (Gelfand–Tsetlin + MGS in C99) and certify the full `966`-orbit `odd-F_1`-only dual SDP. |
| Builds on | [`Move 43`](../2026-12-24_move43-frey-cert-synthesis/README.md) · [`Move 35A`](../2026-12-24_move35-h9pow4-wedderburn-c7-hyperplanes-and-bt-rtdir-lp/README.md) · [`u1-renyi2-stability`](../2026-12-18_u1-renyi2-stability/README.md) |
| Assumption it breaks | Excises unconstrained `Phi_R2(eta)` and `Phi_flat(eta)` (`eta > 0` spike/cap collapses) to isolate true `Phi_Sh(eta)`; replaces continuous relaxations with exact integer fiber multiplicity `S(x) + S(y) <= 3`; replaces Move 43B's 1-parameter `M_k(1/k)` ceiling (`k*gap=0.005023`) with a full `966`-orbit `B_4`-reduced `odd-F_1`-only SDP certified by C99 scalar Jacobi. |

## Track Verdicts & Key Results

### 1. `M44-A` — `Phi_R2` No-Go, `Phi_flat` Collapse & `n <= 5` `Rader-7` `Phi_Sh(eta)` (`10.34 s` on `wick`)
Receipt: [`m44a_phi_shannon_and_flat_rader_out.json`](m44a_phi_shannon_and_flat_rader_out.json) · Script: [`m44a_phi_shannon_and_flat_rader_wick.py`](m44a_phi_shannon_and_flat_rader_wick.py)
- **`Phi_R2(eta)` No-Go — `KILLED` (asymptotically for all `eta > 0`):** `q = (1-a) Unif + a delta_0` (`a = sqrt((e^{eta n}-1)/(vt_7^n - 1))`) lies in `Delta^{stat} ∩ CircPSD` with `Lambda_n(q) == e^{eta n} - 1` and exact crossover `n > ln(2)/eta`. Verified `all_eta_n_ge_1_killed = True`:
  - `n=100, eta=0.01`: `H_2/n = 1.193849 < ln vt_7 = 1.199262` (`gap = -0.005413`), `H_1/n = 1.945910 = ln 7`.
  - `n=500, eta=0.01`: `H_2/n = 1.189275` (`gap = -0.009986 -> -eta`), `H_1/n = 1.945910`.
- **`Phi_flat(eta)` (`0 <= p_x <= e^{eta n} vt_q^{-n}`) — `KILLED` for `eta > 0`:** Controls exact `l2*vt^n = 1.000000, gap = 0.000000`. At `eta=0`, `C_7^{2..5}` stays strictly positive (`0.13575, 0.07997, 0.05349, 0.03783`); for `eta > 0`, packing vertices at the cap `U` drives `gap -> -eta` (`C_7^5`: `eta=0.005 -> -0.00499`, `0.01 -> -0.00988`, `0.02 -> -0.01988`).
- **True Shannon `Phi_Sh(eta)` (`C_7^{1..5}` — survives `eta=0` & small `eta > 0`!):**
  - Controls `C_5^2, C_5^4` at `eta=0`: `delta = 1.11e-16, 3.33e-16`.
  - `C_7^1`: `eta=0: 0.32553 · 0.01: 0.16833 · 0.02: 0.15468 · 0.05: 0.11953` (matches `2026-12-18_u1-renyi2-stability` anchor `0.168333`!).
  - `C_7^3`: `eta=0..0.02: 0.09801` (`H_3` exact!), `0.03: 0.07151`, `0.04: 0.0`.
  - `C_7^4`: `eta=0: 0.26017 · 0.005: 0.21375 · 0.01: 0.16169 · 0.02: 0.12034 · 0.03: 0.0`.
  - `C_7^5` (`16,807v`): `eta=0: 0.35747 · 0.002: 0.25349 · 0.005: 0.20884 · 0.01: 0.16661 · 0.02: 0.0` (exact `I_367` threshold `0.01819`).
  - *(Note: `C_7^1` at `0.002, 0.005` and `C_7^2` at `0..0.01` exceeded `viol <= 1e-3` under mirror-descent penalty and are recorded as `None`, not guessed.)*

### 2. `M44-B` — Exact Integer Projected Fiber Multiplicity `S(x)` (`PASS`, `45.06 s` on `wick`)
Receipt: [`m44b_fiber_multiplicity_obstruction_out.json`](m44b_fiber_multiplicity_obstruction_out.json) · Script: [`m44b_fiber_multiplicity_obstruction_wick.py`](m44b_fiber_multiplicity_obstruction_wick.py)
- **All 4 `C_5` controls (`I_5, KF, KF_chiral, I_3(f)`):** `0` edges, `maxS = 1`, `wf = [1.0, 0.0]`, exact `r_mean['1'] = 2.236068 = sqrt(5)`.
- **All 8 `C_7` witnesses (`I_10..I_12143`, `12,144` rows at `d=8`):** **`0` edges, `viol = 0, eA2 = 0, eA3 = 0`**, and **`0` `k=2` fiber violations**:
  - `I_10`: `maxS=2`, `wf=[0.400, 0.600, 0]`, `r_1=2.9424, r_2=1.5550`
  - `I_33`: `maxS=2`, `wf=[0.697, 0.303, 0]`, `r_1=3.0098, r_2=1.5587`
  - `I_108`: `maxS=2`, `wf=[0.903, 0.097, 0]`, `r_1=3.0194, r_2=1.5065`
  - `I_367`: `maxS=2`, `wf=[0.976, 0.024, 0]`, `r_1=3.0781, r_2=1.5753`
  - `I_1109`: **`maxS=3`**, `wf=[0.867, 0.119, 0.014]`, `r_1=3.0009, r_2=1.4821, r_3=1.0000` (isolated!)
  - `I_1120`: `maxS=2`, `wf=[0.877, 0.123, 0]`, `r_1=2.9181, r_2=1.4861`
  - `I_3686`: `maxS=2`, `wf=[0.978, 0.022, 0]` (`k=2: max_S2=3`)
  - `I_12143` (`12,144` rows): `maxS=2`, `wf=[0.753, 0.247, 0]` (`k=2: max_S2=6, e_A_ge_6=0`)
- **HiGHS LP vs MILP 1-coordinate fiber-multiplicity ceilings:**
  - `C_5^2`: `5.0000 / 5.0000` · `C_5^3`: `12.5000 / 12.0000`
  - `C_7^2`: **`10.5000 -> 10.0000`** (exact `alpha(C_7^2)`) · `C_7^3`: **`36.7500 -> 35.0000`** (exact `alpha_qc(C_7^3)`!)

### 3. `M44-C` — Zero-Matmul `20`-Block `B_4` Wedderburn `H_9^4` `odd-F_1`-Only Certified Bound (`PASS`, `wick` 28c)
Receipts: [`m44c_h9pow4_b4_wedderburn_oddf1_out.json`](m44c_h9pow4_b4_wedderburn_oddf1_out.json) · [`m44c_h9pow4_tight_out.json`](m44c_h9pow4_tight_out.json) · Script: [`m44c_h9pow4_b4_wedderburn_oddf1_wick.py`](m44c_h9pow4_b4_wedderburn_oddf1_wick.py)
- Pure zero-matmul C99/OpenMP Gelfand–Tsetlin + MGS `B_k` builder:
  - `B_2` (`5` blks, `max_b=20`): `ortho_err = 4.44e-16` (`0.00 s`)
  - `B_3` (`10` blks, `max_b=60`): `ortho_err = 2.22e-15` (`0.01 s`)
  - **`B_4` (`20` blks, `max_b=160`): `ortho_err = 6.11e-15` (`0.31–0.42 s`), all `966` `odd-F_1` orbits projected in `0.24–0.25 s`!**
- **C99 scalar Jacobi certified `odd-F_1`-only upper bounds (`[EXT-CONIC] SCS`, `max_co <= 0` exact):**
  - `H_9^2` (`SCS_1e-6:optimal`, `0.40 s`): `ub_rig = 10.948569`, `rt_rig = 3.30886222`, **`k*gap = 0.009353`** (`min_eig = -3.35e-6`, `max_co = -0.0241`).
  - `H_9^3` (`SCS_1e-6:optimal_inaccurate`, `9.81 s`): `ub_rig = 36.241088`, `rt_rig = 3.30928175`, **`k*gap = 0.012771`** (`min_eig = -2.40e-4`, `max_co = 0.0`).
  - **`H_9^4` tight (`SCS_1e-7_40k`, `306.43 s`, `n_free=14, n_diag=70, n_odd=966`):** `raw_lam = 120.052872`, `max_diag = 120.055064`, `min_eig = -3.82e-2`, `max_co = 0.0`, **`ub_rig = 120.093297`, `rt_rig = 3.31039404`, `k*gap = +0.012578`** (**`2.5×` Move 43B's `0.005023`**, **`81.3%`** of Move 35A's full Schrijver `Thm T1-1*` gap `0.015463` — with **zero** `even-F_1` terms!).
  - *(Initial `6k`-iter run gave `raw=120.008951, min_eig=-0.535, ub_rig=120.611684`; compact `t11star_opt` gave `raw=120.548827, ub_rig=120.585757` — both retained in the receipt JSON.)*

## Closing Summary

Corridor unchanged (`3.258840066218353 <= 3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`; both `<` and `=` open). Move 44 cleanly killed two Branch A surrogates (`Phi_R2(eta)` and `Phi_flat(eta)` for `eta > 0`), verified exact integer fiber-multiplicity bounds through `I_12143` (with `C_7^2: 10.5->10.0, C_7^3: 36.75->35.0`), and delivered the first **C99-Jacobi-certified `H_9^4` `odd-F_1`-only upper bound** (`rt_rig = 3.31039404, 4*gap = 0.012578`) purely zero-matmul.
