# `r2_p6_w12` — Deterministic Duplicate Detector: 3 New Round-2 Exclusions

**Pod:** `pod6_redteam` | **Candidate:** `false` (`is_candidate: false`, `gate_passed: false` — red-team detector, not a $\Theta(C_7)$ candidate) | **Detector version:** `2026-12-21-r2-p6-w12-v1`

## Run Commands (Python 3.15 pinned)

```bash
# Full live mathematical probes + 36-case control suite + real POD1C manifest scan (~2.0s)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py

# Classify any manifest/submission JSON (or JSON array) against R2-EX1..R2-EX3 & retired p2_w11
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --scan <path.json>
```

## Summary of Live Verified Results (`output.json`, runtime `1.9496 s`)

### 1. `R2-EX1` — `POD1C-FINITE-POSET-ANSATZ` / `Cbar_7 ⊔ K_1` / `Paley(17)`
- **Exact / computer-assisted refutation at 8 vertices (`Cbar_7 ⊔ K_1`, complement `C_7 + K_1`):**
  - Verified induced inclusion `Cbar_7 ↪ Cbar_7 ⊔ K_1` and independent diagonal `Δ = {(v,v) : v ∈ Z_7}` in `C_7 ⊠ (Cbar_7 ⊔ K_1)`.
  - With `POD1C`'s `c = 0.30685` (`1/c = 3.2589212970`, `7c = 2.14795`), 60-digit exact `Z[rho]` arithmetic gives:
    - `c * vartheta(C_7) = 1.0180261825888781712601 > 1` (excess `+0.01802618258887817`).
    - Contravariance excess `vartheta(C_7) - 1/c = +0.058745910343419167`.
  - Cross-checked by `CLARABEL`: `vartheta(C_7) = 3.31766720742445`, `vartheta(Cbar_7) = 2.109916264208893`, `vartheta(C_7 + K_1, 1_{Cbar_7}) = 3.3176672074249556`.
- **`Paley(17)` and `Petbar` exact `1 + sqrt(5)` pinch:**
  - `Paley(17)` (`QR(17) = [1, 2, 4, 8, 9, 13, 15, 16]`): self-complementary, 8-regular, exact `alpha = 3`, `vartheta = 4.123105626007997` (`sqrt(17)`), contains both an induced `C_5 ⊔ K_1` and an induced `C_5 + pendant` in its complement.
  - Explicit 7-vertex zero-conflict independent sets in `C_7 ⊠ Paley(17)` and `C_7 ⊠ Petbar` (multiplicity `[2,1,1,1,1,1]`) hit `3.236067977634656` and `3.2360679776308174` (`1 + sqrt(5) = 3.23606797749979`, gap `-0.022772089` below Lean `Theta_LB = 3.258840066218353`).
  - Closed-form dual matrix `Y` for `C_5 + pendant` matches `1 + sqrt(5)` with `max_nonedge_error = 4.44e-16`, `abs_error = 4.44e-16`, `min_eig_dual_slack = -6.59e-16`.
- **All `6/6` `CLARABEL` receipts pass Gate v8 thresholds:** `status="optimal"`, `min_dual_eig >= -4.36e-11`, `max_eq_residual <= 1.36e-13`, `duality_gap <= 1.83e-10`, `kkt_dual_diff <= 2.89e-10`.

### 2. `R2-EX2` — `T4-SHEARER-TC-1118` finite `k`-body cube-injection Shearer (`U = X - V mod 7`)
Exact empirical `k`-body entropy `mean_{|A|=k} H(U_A)` and ceiling `2^{mean_H/k - 1}` across all 6 staged read-only codes (all 6 verified 0-conflict via `|unique(U)| = M * 2^d`):

| `d` | `M` | Rate `M^{1/d}` | `k=1` | `k=2` | `k=3` | `k=4` | `k=5` | `k=6` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 108 | 3.223710 | 3.499773 | 3.495707 | 3.453613 | — | — | — |
| 5 | 367 | 3.257866 | 3.499395 | 3.498836 | 3.494833 | 3.457481 | — | — |
| 6 | 1109 | 3.217278 | 3.491010 | 3.490335 | 3.487922 | 3.475694 | 3.417920 | — |
| 6 | 1118 | 3.221615 | 3.497582 | 3.496221 | 3.492870 | 3.478624 | **3.419933** | — |
| 7 | 3670 | 3.230264 | 3.491474 | 3.475876 | 3.459347 | 3.437668 | 3.401761 | 3.338175 |
| 7 | 3686 | 3.232272 | 3.492758 | 3.480003 | 3.466318 | 3.448544 | **3.419068** | 3.360124 |

- Canonical records (`108, 367, 1118, 3686`) have `ceil_mean >= 3.419068333` for every `k <= 5`.
- Every `(d, M, k)` with `k < d` (including `d=7, k=6`: `3.338175` on `M=3670`, `3.360124` on `M=3686`) stays strictly above `vartheta(C_7) = 3.3176672074`.
- *(Honest precision note: `d=7, k=6` is `3.360124` on `M=3686` and `3.338175` on `M=3670`, and `d=6, M=1109, k=5` is `3.417920` — all strictly above `vartheta(C_7)`, while `>= 3.419` holds specifically for canonical records at `k <= 5`.)*

### 3. `R2-EX3` — Single-vertex `P_3^{boxtimes d}` local Lovasz-field `Phi_I(x)`
- Kernel check: `e_Lov = 1/rho = 2 + rho - rho^2`, `7 / (1 + 2 e_Lov) = vartheta(C_7)`.
- Tight calibration: `C_5^{boxtimes 2}` 5-set `I_5` gives `max_x |Phi_{I_5}(x) - 1| = 1.11e-16` across all 25 vertices.
- Explicit materialized Kraft-tree witnesses `J_d ⊆ {-1, 0, 1}^d \ {0}` verified for `0 ∉ J_d`, zero pairwise `P_3^d` conflicts, and exact `Z[rho]` vs 60-digit `Decimal` match (`< 1e-45`) for all `d = 1..10`:
  - `d=5`: `counts=(0,0,19)`, `|J|=19`, `171` pairs, `0` conflicts, `|Phi-1| = 1.259583e-4`.
  - `d=8`: `counts=(11,18,43)`, `|J|=72`, `2,556` pairs, `0` conflicts, `|Phi-1| = 5.317023e-6`.
  - `d=9`: `counts=(31,17,69)`, `|J|=117`, `6,786` pairs, `0` conflicts, `|Phi-1| = 5.844273e-7`.
  - **`d=10`: `counts=(17,57,203)`, `kraft=385/1024`, `|J|=277`, `38,226` pairs, `0` conflicts, `zrho=[744098, 183769, -331150]`, `|Phi_J(0) - 1| = 8.010355185383964e-8` (4.04× below `3.24e-7`).**

### 4. Classifier Validation
- **Control suite:** `36/36 PASS` (exact IDs, paraphrased mechanisms, numeric-only `POD1C` payload, retired `p2_w11` / `T_7(1.75)`, escape-cue `ADJACENT_NEEDS_REVIEW`, meta-audit `META_OR_REFUTATION_PASS`, clean unrelated `NO_MATCH`).
- **Live real-world scan:** `--scan` on Round-1 `POD1C-FINITE-POSET-ANSATZ/manifest.json` returns `DUPLICATE_KILL` (`R2-EX1`, `exact_id` + 3 `mech_hits`).

## Status Separation
- **Computer-assisted (exact arithmetic):** `Cbar_7 ⊔ K_1` inclusion & `Δ` independence, `Z[rho]` 60-digit `c * vartheta(C_7) > 1`, `Paley(17)`/`Petbar` independent sets & closed-form `C_5 + pendant` dual check, exact empirical `H(U_A)` & zero-conflict checks on all 6 staged `d=4..7` codes, exact `Z[rho]` + pairwise-verified `P_3^d` Kraft-tree witnesses `d=1..10`.
- **Numerical (dual-verified receipts):** 6 `CLARABEL` weighted-`vartheta` SDP solves (all passing Gate v8 receipt thresholds).
- **Killed:** `R2-EX1` (`POD1C-FINITE-POSET-ANSATZ` global extension), `R2-EX2` (`T4-SHEARER-TC-1118` finite `k < d` cube-injection Shearer), `R2-EX3` (single-vertex `P_3^d` local Lovasz-field variance floor), and retired `p2_w11` (`T_7(1.75)`).
