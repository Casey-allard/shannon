# Move 36 — Multi-Template Keyed Blowups (`Thm T3-2a`), `Q_H` (`H=<(1,2,3)>`) Limits & `Track W` `C_5[P^*]` (`TH(C_5bar)`)

| Field | Value |
| :--- | :--- |
| Status | **closed** (**`PASS 16/16, 0 FAIL`**, zero-shared-code [`checks/verify_move36.py`](checks/verify_move36.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Builds on | [`Convocation 8`](../2026-12-24_convocation8-post-move33-review-board-and-blackboard/README.md) (`Thm T3-2a`, `Q_H` invariants, `T4-2` `TH(C_5bar)` correction) |
| Scope | `Unrestricted Theta = vartheta` / `LB > C23` (`36A`) · `Q_H one-way` (`36B`) · `Track W` `S6` (`36C`) |

---

## Summary (`wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`)

### `36A` — `Thm T3-2a` Multi-Template Compatible-Shift Keyed Blowups (`0.87 s`)
- Template library: `10` independent `C_7^3` templates (`[7, 7, 7, 5, 4, 5, 5, 4, 6, 4]`: `3` chiral orientations of `H = <(1,2,3)>` plus `I_33`'s exact `7` coordinate-0 slices `T_33`).
- **`C_7^5` (`C_7^2 -> Gamma_Tbar(C_7^3)`):** multi-template best = **`204`** (`|U| = 39`, `ok=True`; `T_33`-only = `199`; below `I_367 = 367` / benchmark `368`).
- **`C_7^6` (`C_7^3 -> Gamma_Tbar(C_7^3)`):** multi-template best = **`498`** (`|U| = 97`, `ok=True`; below `I_1109 = 1,109` / benchmark `1,198`).

### `36B` — `Q_H` One-Way Limits (`2.04 s`, `H = <(1,2,3)>`, `|S|=26, |S^c|=22, vt=5.216755`)
- **`alpha(C_7^2; Q_Hbar)`:** 32-core SA pushed the lower bound from trivial `21` (lift `147`) to **`41` (`lift = 287` valid independent set in `C_7^5`, beating `36A`'s multi-template `204` by `+83`!)**, still below the A1-corrected benchmark **`>= 53`** (`7×53 = 371 > 367`; Lovász UB `vt(C_7^2 ⊠ Q_H) = 57.4204`).
- **`alpha(Q_H^3)` (`117,649` vertices):** iterated local search from `Q_H^2 × Q_H` reached **`75`** (`rate = 4.217163`, valid independent set, below `C23` target `>= 121` / `4.944147`).

### `36C` — `Track W` `C_5[P^*]` under A1-Corrected **`TH(C_5bar)`** (`0.27 s`)
- **Explicit `TH(C_5bar)` verification (`A5[i,j] == 1 -> Y[1+i, 1+j] == 0`, NOT `TH(C_5)` `2.022588`):**
  - Uniform `C_5` control: **`lambda = 2.2360679771`** (`= sqrt(5)`), `rank = 3`, `eff_theta = 2.236068`, `deph = 0.538712`, `D_spec = 0.266007`, `id_err = 2.2e-16`.
  - **`P* = [359, 19, 8, 8, 348] / 742`:** **`lambda = 1.2135175175`**, `rank = 3`, `d_opt = [0.501982, 0.448229, 0.353128, 0.325227, 0.497916]`, `Z_dual ebar_max = 1.78e-13`, `comp_slack = 7.22e-10`.
  - Reversible `S_{P*}` (`d = 1..6`, separable Kronecker spectrum): `eff_theta_1 = 1.065144`, `deph = 0.627412`, **`D_spec = 0.207379`** (`id_err = 0.0e+00`).
  - *Honest note on stationary `5×5` Markov no-edge search:* without `TH(C_5bar)`-orthogonality constraints, `T[E(C_5)] = 0` allows the trivial fixed-point chain `T = I` (`h_KS = 0.0 < ln(1.213518)`), confirming future `P_inf^{stat}(C_5, P*)` tests must impose `TH(C_5bar)`-face orthogonality directly.

## Artifacts & Verification
- Scripts: [`move36a_multitemplate_blowup_wick.py`](move36a_multitemplate_blowup_wick.py) · [`move36b_qh_limits_wick.py`](move36b_qh_limits_wick.py) · [`move36c_trackw_c5pstar_wick.py`](move36c_trackw_c5pstar_wick.py)
- Outputs: `move36{a,b,c}_*_out.json`
- Independent verifier: [`checks/verify_move36.py`](checks/verify_move36.py) (**`16/16 PASS, 0 FAIL`**)
