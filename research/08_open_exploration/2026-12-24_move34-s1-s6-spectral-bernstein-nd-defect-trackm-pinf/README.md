# Move 34 — Unified `S1` + `S6` Keying-Invariant Spectral–Bernstein, `n*(D)`-Tight Defect Hunt, Track M Off-Face `S`-Expansion & `B_0(3)`-Enforced `P_inf^{stat}(C_7)`

| Field | Value |
| :--- | :--- |
| Status | **closed** (`PASS 124/124, 0 FAIL`, zero-shared-code `-B -W error`, `WICK CLEAN`) |
| Date | 2026-12-24 |
| Builds on | [`Convocation 8`](../2026-12-24_convocation8-post-move33-review-board-and-blackboard/README.md) (`T2-2`, `T2-1`, `T3-1`/`Thm T3-1b`, `T1-2`, `Thm T2-M` Part 2, `T4-2`) |
| Scope | **`Unrestricted Theta(C_7) < vartheta`** (`S1` + `S6` Track M) — breaks fixed-degree `RLT-3`, killed `E_add`/`R_{U^3}`, Conv 7 `T3-1`'s flawed `r*(D)`-only filter (`Disproof T3-1w`), and `WL-T4-2`'s `B_0(2)`-only cheat. |

---

## Summary (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, `WICK CLEAN`)

### `34A` — `T2-2`/`T2-1` Spectral–Bernstein & 8-Cone FFT (`48.4 s`)
- **Pure-FFT Dykstra PGA (`C_7^{4,5,6}`, `N = 2,401..117,649`):** Zero random-start PGA runs beat `H_3`'s `D_spec = 0.088126` or `F_n(u_1^2)^{1/n} = 0.923962` (`b0_err <= 8.91e-13` on `C_7^{4,5}`, `<= 3.25e-10` on `C_7^6`):
  - `C_7^4`: `max_F_rt = 0.848892`, `min_H = 0.473495`, `min_mu = 0.331410`
  - `C_7^5`: `max_F_rt = 0.828923`, `min_H = 0.547157`, `min_mu = 0.378403`
  - `C_7^6`: `max_F_rt = 0.812165`, `min_H = 0.602607`, `min_mu = 0.420508`
- **Exact Galois 8-cone breakdown on ALL pure-kernel Lean sets (`ShannonC7/`):**
  - `C_5^4` keyed-flat control: `max_all = 1.000000000000`.
  - `C_7^2 I_10`: `top_xi=[3,6] (C101)=0.548461`, `C111_E=0.0000`, `C101_E=2.0145`.
  - `C_7^3 I_33`: `top_xi=[1,1,4] (C101)=0.471587`, `C111_E=1.2562`, `C101_E=3.8774`.
  - `C_7^4 I_108`: `top_xi=[1,1,0,3] (C101)=0.480645`, `C111_E=9.3306`, `C101_E=5.9305`.
  - `C_7^5 I_367`: `top_xi=[0,3,1,6,6] (C101)=0.442102`, `C111_E=27.3770`, `C101_E=7.5827`.
  - **`C_7^6 I_1109`: `top_xi=[0,0,0,0,0,3] (C001!)=0.461291`**, `C111_E=70.3660`, `C101_E=15.6811` (weight-1 character exceeding exact `P_n` ceiling `u_1^2 = 0.307979` via `delta_6 > 0`).
  - `C_7^8 I_12119` (128k bitshift samples): `C101_max >= 0.37245`, `C111_max >= 0.18290`.
  - `C_7^9 I_39652` (128k bitshift samples): `C111_max >= 0.10031`, `C101_max >= 0.01113`.

### `34B` — `T3-1` Dual-Space `n*(D)`-Tight Defect Hunt (`1486.71 s`, `any_C5=False`, `any_C7=False`)
- Controls exact: `C5_D3 = 1.29179607x`, `D_hex = 1.23275865x`.
- **ZERO violations of `Delta_break(D) > 0`** across all 8 realizable full-rank code families (`orth <= 3.76e-14`):

| Family | `r_real` | `|D|` | `max ||f||_2^2` | Ratio | `Delta_break` | Distinct `D` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5 [5,3]` | `1` | `4` | `0.35278640` | `0.788854` | `-0.147364` | `5,646` |
| `C_5 [6,4]` | `2` | `4` | `0.20000000` | **`1.000000`** | `+0.000000` | `1,482` |
| `C_5 [7,4]` | `1` | `5` | `0.35278640` | `0.788854` | `-0.147364` | `2,774` |
| `C_7 [6,3]` | `3` | `17` | `0.14285714` | **`1.000000`** | `+0.000000` | `4,339` |
| `C_7 [7,3]` | `2` | `4` | `0.23085101` | `0.844754` | `-0.086699` | `4,816` |
| **`C_7 [8,4]`** | `4` | `72` | `0.06099118` | `0.816704` | `-0.104054` | `288` |
| **`C_7 [9,4]`** | `3` | `47` | `0.14285714` | **`1.000000`** | `+0.000000` | `352` |
| **`C_7 [10,4]`** | `2` | `25` | `0.23085101` | `0.844754` | `-0.086699` | `408` |

### `34C` — `T1-2` Track M Off-Face `tau_{d,k}(eps)` & `Thm T2-M` Part 2 (`1.81 s`)
- `C_5^4` keyed-flat control: `1.000000000000` for all `k = 0..4`.
- **`T1-2` off-face `E_{d,k}` stays strictly bounded away from `0` for `eps <= 0.01`** across all `(d,k)`:
  - `d=2,k=1`: `min_tot = 1.06680`, `eps=1e-4: 0.1321`, `eps=1e-2: 0.1189`
  - `d=3,k=1`: `min_tot = 1.06751`, `1e-4: 0.1291`, `1e-2: 0.0960`
  - `d=3,k=2`: `min_tot = 1.20823`, `1e-4: 0.3720`, `1e-2: 0.3336`
  - `d=4,k=1`: `min_tot = 1.07533`, `1e-4: 0.1528`, `1e-2: 0.0865`
  - `d=4,k=2`: `min_tot = 1.16154`, `1e-4: 0.3746`, `1e-2: 0.3315`
  - `d=4,k=3`: `min_tot = 1.27119`, `1e-4: 0.7240`, `1e-2: 0.5746`
  - `d=5,k=2`: `min_tot = 1.17449`, `1e-4: 0.4283`, `1e-2: 0.3665`
  - `d=5,k=3`: `min_tot = 1.32389`, `1e-4: 0.7870`, `1e-2: 0.5849`
- **`Thm T2-M` Part 2 (`S_z` fiber entropy identity; Part 1 cites Stage 26 `Thm U20-2/U22-2`):** `(2,1) Psi = 10.317667 (n_cross=0, id_err=0.0)`, `(3,1) Psi = 33.824088 (n_cross=0, id_err=1.11e-15; note Stage 26 Thm U20-2's 34.224824 beats our 12-start local optimum)`.

### `34D` — `T4-2` `B_0(3)`-Enforced `P_inf^{stat}(C_7)` (`9.82 s`)
- `0/64` non-additive `1`-step Markov chains achieved strict `B_0(3)` feasibility (`< 1e-4`) via penalty SLSQP from non-circulant seeds (closing `WL-T4-2`'s `B_0(2)`-only `1.245257` leak).
- Periodic `P = 3..6` blocks in `P_P` (`b0_err <= 7.11e-17`): `1.708301, 1.781168, 1.826125, 1.848466` — all well above `H_3 = 1.297273`.

## Artifacts & Verification
- Scripts: [`move34a_spectral_bernstein_cones_wick.py`](move34a_spectral_bernstein_cones_wick.py) · [`move34b_nd_tight_defect_hunt_wick.py`](move34b_nd_tight_defect_hunt_wick.py) · [`move34c_trackm_sexp_fiber_wick.py`](move34c_trackm_sexp_fiber_wick.py) · [`move34d_pinf_stat_b03_wick.py`](move34d_pinf_stat_b03_wick.py)
- Outputs: `move34{a,b,c,d}_*_out.json`
- Independent verifier: [`checks/verify_move34.py`](checks/verify_move34.py) (**`124/124 PASS, 0 FAIL`**)
