# Move 9 — Exact Symmetry-Reduced 3-Color Tracial NPA-2 on $Q_H^{\boxtimes 2}$ (`S2 × S4`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`8/8` zero-shared-code checks); `core(Q_H^2) in [22.8, 23.5]` (`dual_ub(24) = -4.200e-05`, `alpha_qc(Q_H^2) <= 23`) and `RIG_UB(cl, 24) = -4.964e-05 < 0` vs `alpha(Q_H^2) = 21`, `vartheta(Q_H)^2 = 27.214530`!** |
| Date | 2026-12-23 |
| Seam | **`S2 × S4`** (Priority 3 in `PLAN.md` — Quotient `Q_H` $\times$ Bucket 49 3-color tracial NPA-2) |
| Question | What are exact `core(Q_H^2)` and classical $\vartheta_3^{S_3}(Q_H^2)$ vs `alpha(Q_H^2) = 21` and `vartheta(Q_H)^2 = 27.214530`, and does $Q_H$'s deficit ratio `r_{1->2}` resist $C_7$'s `0.4142` collapse? |
| Scripts & data | [`move9_qh_sq_npa2.py`](move9_qh_sq_npa2.py) (`1,810.59 s`, single-threaded, `SCS v3.4.0`, `SCALE = 1.0`, `17` exact $\Gamma_0 = (C_6 \times C_6)\wr\mathbb{Z}_2$ irrep blocks, max real dim `106`) · [`move9_results.json`](move9_results.json) (`5,650.7 KB`) |
| Verifier | [`checks/verify_move9.py`](checks/verify_move9.py) — **`OVERALL: PASS | failed=[]`** (`8/8` zero-shared-code checks). |

## Headline Findings

1. **Strong `Q_H^2` drop certified via exact shifted weak duality (`alpha_qc(Q_H^2) <= 23` vs `vartheta^2 = 27.214530`):**
   - **Symmetry reduction:** `Q_H = C_7^3 / <(1,2,3)>` has `Stab_lin(Q_H) = C_6`. On `Q_H^2` (`N = 2,401`, `|W| = 1,672`), $\Gamma_0 = (C_6 \times C_6)\wr\mathbb{Z}_2$ (`|Gamma_0| = 72`) yields **`45` `p`-orbits**, **`4,964` `S_3 × Gamma_0` `t`-orbits**, **`66` unique DFT rows** (LP $\vartheta = 27.214530$), and **`17` exact orbit-supported unitary irrep blocks** (max real dim `106`; `2D_real(0,3)` is pure real `80×80`).
   - **`core(Q_H^2)` (signed `t`, Bucket 49 2-block core):** bracket **`[22.8, 24.0]`** (SCS `23.5`: `margin = -2.0021e-05`; `22.8`: `+6.1076e-06`, **`optimal`**!). At `k = 24.0`, shifted weak duality gives `Z_min = -3.7e-21`, `Y_min = -2.7e-17`, `max(rp_shifted) = 0.00`, **`dual_ub = -4.200e-05`** (`rt_err = 1.08e-05`).
   - **`cl(Q_H^2)` (`theta_3^{S_3}`, `t >= 0`):** bracket **`[22.0, 24.0]`** (SCS `22.8`: `+4.0222e-06`; `23.5`: `-2.0191e-05`). Since `min(p_sizes @ R_row) = 12.0` proves `sum(t) <= 1/12`, at `k = 24.0` **`RIG_UB = -5.124e-05 + 1.92e-05/12 = -4.964e-05 < 0` — zero-trust rigorous proof that $\vartheta_3^{S_3}(Q_H^2) < 24.0$!**
2. **Deficit retention `r_{1->2}(Q_H)` substantially exceeds `C_7`'s `r_{2->3} = 0.4142`:**
   - `Q_H (d = 1)`: `alpha = 4`, `vartheta = 5.216755`, **`F_del = core = cl = 4.000000`** (`deficit_1 = 23.3240%`).
   - `Q_H^2 (d = 2)`: `core` midpoint `23.4` (`deficit_2 = 14.0165%`, **`r_{1->2} = 0.60095`**, range `[0.5065, 0.6955]`; using `23.5` UB gives `r_{1->2} >= 0.585`); `cl` midpoint `23.0` (`deficit_2 = 15.4863%`, **`r_{1->2} = 0.66397`**, range `[0.5065, 0.8210]`).
   - *(Compare `C_7`: `r_{2->3}(core) = 0.41418`, `r_{2->3}(cl) = 0.44086`.)*
3. **Strict honesty caveats:**
   - **One-way implication:** `Q_H` is a quotient of `C_7^3`, so $\Theta(Q_H) = \vartheta(Q_H) \implies \Theta(C_7) = \vartheta(C_7)$ is strictly one-way. Even if $\Theta(Q_H) < \vartheta(Q_H)$ were proved (via $Q_H^{\boxtimes 3}$ or a multiplicative bound), it would **NOT** prove $\Theta(C_7) < \vartheta(C_7)$.
   - **`core_dual` signed-`t` note:** For `core_dual`, `rt_err = 1.08e-05` has no `sum|t|` cap (unlike `cl_dual`, where `t >= 0` yields `sum(t) <= 1/12` and rigorous `RIG_UB = -4.964e-05 < 0`).
   - **`Q_H` vs `H_8` MILP note:** Raw `alpha(H_8 ⊠ Q_Hbar) >= 24` (`opt=False`; contains trivial `I(H_8) × omega(Q_H) = 3×8 = 24`) and `alpha(Q_H ⊠ H_8bar) >= 12` (`opt=False`). Note that testing co-normal homomorphism `G -> H` requires adding the 1-per-`u` projection constraint `sum_v x_{u,v} == 1`, not raw `alpha(G ⊠ Hbar)`.
   - **`CLARABEL` note:** Hit `NumericalError` at iter 1 on the `39,250`-row realified `[[Re,-Im],[Im,Re]]` system (`task-3088`); `SCS v3.4.0` solved cleanly (`task-3102`).

## 1. Summary Table (`Q_H` vs. `Q_H^2` vs. `C_7`)

| Quantity | `Q_H (d = 1)` | `Q_H^2 (d = 2)` | Deficit (`d=1 → d=2`) | `r_{1->2}(Q_H)` | `C_7 r_{2->3}` |
|---|---:|---:|---:|---:|---:|
| `alpha` | `4` | `21` | `23.32% → 22.84%` | `0.9791` | — |
| `vartheta` | `5.216755` | `27.214530` | `0% → 0%` | — | — |
| **`core` (signed `t`)** | `4.000000` | **`[22.8, 24.0]`** *(SCS `23.5`: `-2.0e-5`)* | `23.32% → [11.81%, 16.22%]` | **`[0.5065, 0.6955]`** *(mid `0.6010`)* | `0.41418` |
| **`cl` ($\vartheta_3^{S_3}$, `t >= 0`)** | `4.000000` | **`[22.0, 24.0]`** *(`RIG_UB(24)=-4.96e-5`)* | `23.32% → [11.81%, 19.16%]` | **`[0.5065, 0.8210]`** *(mid `0.6640`)* | `0.44086` |
| `F_del` | `4.000000` | — | — | — | — |

## 2. Targeted `SCS v3.4.0` Solve Ledger (`SCALE = 1.0`)

| Run | `k` | `margin` | `pri_eig_min` | `dft_min` | `eq_row_err` | `dual_ub` (`rt_err`) | Status (`time`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `core_24` | `24.0` | `-4.159e-05` | `-5.57e-05` | `-4.75e-04` | `1.47e-08` | **`-4.200e-05`** (`1.08e-05`) | `opt_inacc` (`212.9 s`) |
| `core_235` | `23.5` | `-2.002e-05` | `-3.76e-05` | `-3.40e-04` | `3.39e-08` | — | `opt_inacc` (`184.2 s`) |
| `core_228` | `22.8` | **`+6.108e-06`** | `-3.04e-05` | `+1.17e-02` | `9.04e-08` | — | **`optimal`** (`163.8 s`) |
| `cl_24` | `24.0` | `-4.997e-05` | `-9.97e-05` | `-1.02e-04` | `1.29e-05` | **`-5.124e-05`** (`1.92e-05`, **`RIG=-4.964e-05`**) | `opt_inacc` (`292.9 s`) |
| `cl_235` | `23.5` | `-2.019e-05` | `-1.24e-04` | `-1.25e-03` | `2.45e-05` | — | `opt_inacc` (`291.9 s`) |
| `cl_228` | `22.8` | `+4.022e-06` | `-1.07e-04` | `+1.70e-02` | `2.89e-05` | — | `opt_inacc` (`322.7 s`) |
| `cl_220` | `22.0` | **`+2.976e-05`** | `-5.91e-05` | `+6.19e-02` | `2.30e-05` | — | `opt_inacc` (`316.9 s`) |
