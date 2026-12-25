# Move 47 — True Aperiodic `C_5` Calibration Repair, `cg_1^Q` Gate & `B49` Rader-7 `B_0`-vs-Complement Audit

_Date: 2026-12-25 · Status: `closed` · `47/47 PASS (0 FAIL)` · ZERO-MATMUL AST: `4` files, `26,944` nodes, `0` violations · Local single-threaded (`-B -W error`) · `ShannonC7/` untouched_

## Executive Summary

Move 47 executed the Convocation 11 hygiene, calibration-repair, fast-gate, and Fourier-audit package (`47A + 47B + 47C`):

- **`47A` (`PASS`, `AST=0`, `5,897` nodes, `0.0727 s`, `max_diff_a1 = 0.00e+00`):**
  - Restored true nonlinear `C_5` controls with mandatory `assert len(periods) == 1` on chiral controls:
    - `KF_chiral` (`C_5^4`, `25v`): `0` edges, `periods=1`, `e_off=0.0`, `Rader-5 u_1 = 5.69e-17`, `T2-Ribet-1 = 5.55e-17`.
    - `I_3(f)` (`C_5^6`, `125v`): `0` edges, `periods=5`, `e_off=0.0`, `Rader-5 u_1 = 1.28e-16`, `T2-Ribet-1 = 1.11e-16`.
    - `I_3^ch(f)` (`C_5^6`, `125v`): `0` edges, `periods=1`, `e_off=0.0`, `Rader-5 u_1 = 1.28e-16`, `T2-Ribet-1 = 8.33e-17`.
    - Documented `scripts/calibration_suite.py`'s `c5_nonlinear_keyed_flat_4d()` has `|periods| = 5` (shift `(0,0,v,2v)`).
  - Emitted formal **`T4-KILL-1` closure receipt** retiring `Phi_Sh(eta>0)`, `psi_n(beta>0)`, `T2-1` (`Phi_{R_alpha}(eta>0)`), and `M-T3-1` (`psi_k^{Q_H^+}(beta>0)`) — exact `0.00e+00` match vs Convocation 11 `a1_conv11_probes.json`.
  - Updated [`docs/OBSTRUCTION_MATRIX.json`](../../../docs/OBSTRUCTION_MATRIX.json) seam `S1` (equicontinuity requirement at $\eta=0^+$ + `T4-KILL-1` retirements; `atlas_query: OK`). Recorded errata for read-only `move43/LEAN4_SPECS.md §4` and `m43c_scorecard_out.json` (`m40b_c7_3_qh_lb: 145`).
  - Verified explicit `GL(2,7)` isomorphism `[[0,2],[1,3]]` from `Q_{H_0}` (`<(1,5,3)>`, $H_0^\perp = H_3$) to `M41-A` `Q_H` (`<(1,2,3)>`), `m41a_Hperp_equals_exact_orth_of_123 = True`, and exact DFT mode counts (`17` active / `32` zero on `Q_H, Q_H^+`; `5` active / `20` zero on `Q_{H_5}`).

- **`47B` (`CLOSE_T4_C11_1`, `AST=0`, `5,297` nodes, `2.449 s`, `[EXT-CONIC]` `HiGHS` + `CLARABEL` `chordal=False`):**
  - Evaluated fractional clique-LP `Q(G)`, global `floor(vt(G))`, and localized orbit-averaged `{0,1,2}` CG-1 cuts `N * floor(vt(G[S], a)) / sum(a)` across `C_5^2` (`27` pats), `Cbar_7^2` (`44` pats), `C_7^2` (`46` pats), and `G_27` (`24` pats):
    - `C_5^2`: `Q=6.25`, `vt=5.000000`, `best_loc_TH=5.000000` (`0` beats).
    - `Cbar_7^2`: `Q=5.444444`, `vt=4.451747`, `best_loc_TH=4.451747` (`0` beats).
    - `C_7^2`: `Q=12.25`, `vt=11.006916`, `best_loc_TH=10.500000` — **sole beat is `two_rows` (`C_7 ⊠ K_2`)**, identically `(7/2)^{2-1}·α(C_7) = 10.5` (the `M45-B` fiber-LP closed form, rate $\to 3.5 > \vartheta(C_7)$). **`0` non-`M45-B` localized beats.**
    - `G_27`: `Q=9.0`, `vt=9.0`, `best_loc_TH=9.0` (`0` beats).
  - Cleanly archives `T4-C11-1` / `F16-C1`.

- **`47C` (`OUTCOME_B_OFF_B0_REQUIRED`, `AST=0`, `13,301` nodes, `89.090 s`, `[EXT-CONIC]` `CLARABEL` `chordal=False`):**
  - **Part 1 — Exact `exp206` (`C_7^2`) 2D Rader-7 Fourier split** (Parseval verified):
    - `Z_a` (`||·||_F = 1164.45`): `trace = 0.034% {0} / 98.996% B_0\{0} / 0.970% comp`; `Frob = 99.994% B_0×B_0 / 0.006% comp×comp`.
    - `Y_1` (`||·||_F = 36770.18`, `offdiag = 72.22%`): `trace = 0.502% {0} / 91.674% B_0\{0} / 7.824% comp`; `Frob = 88.914% B_0×B_0 / 10.318% B_0×comp / 0.752% comp×comp`.
    - Regularization blocks small: `Z_b = 10.12`, `Y_2=Y_3=Y_4 = 9.14`.
  - **Part 2 — Direct `B_0`-restricted `core_NPA2` (`Z_a + Y_1`, signed `t`, pure-scalar irreducible `B_d` Wedderburn blocks, `ortho <= 3.3e-15`):**

    | Graph | `full` | `Za_B0_only` | `Za_Y1_B0_both` | $\vartheta^d$ | Gap Kept (`Za_B0`) | Gap Kept (`Both_B0`) |
    |---|---:|---:|---:|---:|---:|---:|
    | `C_5^2` | `[4.999996, 5.000012]` | `[4.999985, 5.000004]` | `[4.999985, 5.000004]` | `5.000000` | exact | exact |
    | `C_7^2` | **`[10.301288, 10.301312]`** | **`[10.301295, 10.301326]`** | **`[11.006909, 11.006940]`** | `11.006916` | **`99.998%`** | **`0.000%`** |
    | `C_7^3` | **`[35.243371, 35.243410]`** | **`[35.243380, 35.243446]`** | **`[36.517443, 36.517509]`** | `36.517283` | **`99.997%`** | **`0.000%`** |

    - **Decisive Outcome B:** `Z_a` outside `B_0` is essentially irrelevant (`>99.997%` gap preserved when dropped), **but restricting `Y_1` to `B_0` destroys `100.0%` of the `B49` gap on both `C_7^2` and `C_7^3`**! Thus `S1` (`B_0`-only $u_1$-face) and `B49` are structurally separated: `B49`'s power lives strictly in `Y_1`'s `±3` cross-frequency coupling.
    - **URGENT Move 48A Cross-Check Flag (`r_{2->3}` tolerance discrepancy):** Using unscaled `margin >= -1e-7` (matching direct `40×40` `C_7^2`: `mar(10.3010)=+8.66e-7`, `mar(10.3013)=-8.08e-8`, `mar(10.30282)=-4.88e-6`), `m47c` obtained **`C_7^2 = 10.301312` (`6.4106%` deficit)** and **`C_7^3 = 35.243410` (`3.4884%` deficit, `mar(35.2634)=-2.231e-6`)**, yielding **`r_{2->3} = 0.544167 > 3/7`** — vs Move 2's `1/N`-scaled tolerance (`10.302820 -> 35.549779`, `r_{2->3} = 0.414179 < 3/7`)! **Move 48A MUST re-verify `C_7^3` `core_NPA2`, `classical θ_3^{S_3}`, AND full Stage 29 `Tracial-NPA_2` at exact dual margin precision (`1e-9`)!**
  - **Part 3 — Exact `G_27 = SRG(27,10,1,5)` positive control (`3.88 s`):**
    - `signed_core_npa2 = [7.0000076, 7.0000105]`, `b49 = [7.0000012, 7.0000014]` (`== 7 = Haemers minrk = Θ(G_27) < 9 = ϑ(G_27)`), `Y_gm_trace = 0.999999999982`.

## Closed Buckets / Assumptions Broken

- **Closes `T4-C11-1` / `F16-C1`** (no non-`M45-B` localized CG-1 cut beats `ϑ(C_7^2)` or `ϑ(G_27)`).
- **Formally retires `Phi_Sh(eta>0)`, `psi_n(beta>0)`, `T2-1`, `M-T3-1`** via `T4-KILL-1` receipt and updates `S1` in `docs/OBSTRUCTION_MATRIX.json`.
- **Cleanly separates `S1` (`B_0` face) from `B49` (`Y_1` `±3` cross-modes)** and flags the `r_{2->3}` scaling-tolerance discrepancy (`0.5442` vs `0.4142`) for immediate resolution in Move 48A.

## Artifacts & Reproduce

- [`m47a_calibration_and_kill_receipt.py`](m47a_calibration_and_kill_receipt.py) · [`m47a_out.json`](m47a_out.json)
- [`m47b_cg1_gate.py`](m47b_cg1_gate.py) · [`m47b_out.json`](m47b_out.json)
- [`m47c_b49_fourier_split.py`](m47c_b49_fourier_split.py) · [`m47c_out.json`](m47c_out.json)
- [`checks/verify_move47.py`](checks/verify_move47.py) (`47/47 PASS, 0 FAIL`, `26,944` AST nodes, `0` viol)

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-25_move47-calibration-repair-cg-gate-and-b49-fourier/checks/verify_move47.py
```
