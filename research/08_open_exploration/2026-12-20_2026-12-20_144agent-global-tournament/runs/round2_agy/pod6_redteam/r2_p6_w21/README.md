# r2_p6_w21 — Diagonal Equilibration & Symmetric Ruiz Rescaling Audit for `d=4` Terwilliger-Sized SDPs (`CLARABEL` vs `SCS`)

- **Pod:** `pod6_redteam`
- **Extends:** Round 1 [`p6_w03`](../../round1/pod6_redteam/p6_w03/README.md) scale-disparity probe
- **Status:** `numerical` (reusable equilibration & triple-metric PSD audit tool; **not** a $\Theta(C_7)$ candidate)
- **Runtime:** `270.03 s` (`135` main `d=4` 19-block solves + `6` deep `SCS_1e-10` 5k-iter solves + `12` `C_5 @ sqrt(5)` tight controls)
- **Environment:** Python `3.15.0`, `numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `scs 3.4.0` (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 -B -W error`)
- **Closest Obstruction Buckets:** `[3, 20, 27]` (Lovász $\vartheta$ and fixed-level Terwilliger are closed as upper-bound strategies; used here purely as exact ground-truth cores and `d=4` block geometry for numerical solver auditing.)

## Files

- [script.py](script.py) — blind data-only equilibration (`block_scalar`, `diag_jacobi`, `ruiz_sym_10`), triple-metric PSD witness auditor, exact `B_4` orbit geometry calculator, non-congruent Ruiz counterexample, and 19-block `d=4` benchmark runner.
- [output.json](output.json) — complete numerical results, confusion matrices, false-optimal diagnostics, `SCS_1e-10` deep sweep, `C_5` controls, and recommended tolerances.
- [submission.json](submission.json) — structured Round-2 submission record.

## Exact `d=4` `B_4` Terwilliger Geometry & Non-Congruent Ruiz Proof

- **Hyperoctahedral `B_4 = Z_2^4 ⋊ S_4` orbits on `Z_7^4` (`2,401` vertices):**
  - `35` total orbits (`1` root, `4` in `N(0)`, **`30` in `Nbar(0)`** covering `2,320` vertices).
  - Exact orbit sizes: `1..192` (**`192:1`** ratio overall; `8..192`, **`24:1`** in `Nbar(0)`). Histogram: `[(1,1),(8,3),(16,3),(24,3),(32,3),(48,3),(64,6),(96,9),(192,4)]`.
  - Exact Schur-Weyl block sizes on $(\mathbb{C}^4_+ \oplus \mathbb{C}^3_-)^{\otimes 4}$: **`19` blocks** `[60, 60, 60, 45, 40, 36, 35, 32, 30, 20, 18, 15, 15, 15, 12, 6, 4, 3, 1]`, `sum_dim = 507`, `sum_tri = 10,491`.
  - Uniform `d=4` moment-scale estimate: $M_{00} = 1$, $x_v = (\vartheta(C_7)/7)^4 = 0.050459$, $x_v^2 = 0.002546$, giving $M_{00}/x_v^2 \approx 392.8$ and $M_{00}/x_v^2 \times \max|\mathcal{O}| \approx 75{,}409$.
- **Exact `3×3` counterexample (proved):** For PSD rank-2 $M = v_1 v_1^T + v_2 v_2^T$ (`min_eig = -4.81e-16`), entrywise scaling (as naive conic-column `svec` Ruiz does: `diag=1, off-diag=2`) yields **`min_eig = -1.372281`** (indefinite!). Symmetric congruence Ruiz $D M D$ (`d = [1, 1/√2, 1/√2]`) preserves PSDness (**`min_eig = -1.11e-16`**) and collapses row spread `2.0 → 1.0000000000000002`.
- **Read-only `bf58fc3d` `E_triv` re-audit:** `unscaled = -1.920e-9`, `block_rel = -0.064524` (`-6.45%`), `eq_rel = -0.064524`; rejected by both Gate v8 (`-1e-9`) and triple-metric auditor (`-1e-8` relative), falsely accepted by status-only and unscaled `-1e-8`.

## Main `d=4` 19-Block Equilibration Results (`135` Solves: `7` Infeasible + `2` Feasible × `5` Regimes × `3` Solvers)

Each scenario embeds an exact congruence-scaled `C_7^2` (`49×49`) Lovász dual LMI inside `B00` (`60×60`) alongside 18 coupled companion blocks (`B01..B18`) with row-scaled equality constraints. Because `s_k > 0` and `D_adv_k >> 0`, infeasibility iff `delta > 0` is **exact**. All rescaling vectors are computed **blindly from the affine coefficient magnitude envelopes `W_k`** (zero oracle knowledge of `D_adv_k` or `s_k`).

| Regime | Max Row Spread After | Median Time | `CLARABEL` Crashes (of 18) | Infeas Certified (`CLARABEL`, /14) | Infeas False `optimal` (All, /21) | Infeas False `optimal` (`CLARABEL`, /14) | Infeas Certified (`SCS`, /7) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `raw_solver_eq_on` | `10,006,914.70` | `0.879 s` | **`8`** | `0/14` | `4/21` | `2/14` | `0/7` |
| `raw_solver_eq_off` | `10,006,914.70` | `0.936 s` | `0` | `0/14` | **`13/21`** | **`10/14`** | `0/7` |
| `block_scalar` | `10,006,914.70` | `1.216 s` | **`2`** | `6/14` | `1/21` | `1/14` | `0/7` |
| `diag_jacobi` | `27.57` | `0.933 s` | `0` | `6/14` | `1/21` | `0/14` | `0/7` |
| **`ruiz_sym_10`** | **`1.00`** | `0.972 s` | **`0`** | **`12/14`** | `1/21` | **`0/14`** | `0/7` |

- **Headline `mixed_d4_terw_d1e-6` (`inter=1e-3`, `intra=1e-2` i.e. `1e4:1` entry spread, `row=1e6:1`):**
  - `raw_solver_eq_on`: both `CLARABEL` profiles crashed with `SolverError`; `SCS_1e-8` returned `optimal_inaccurate` with `unscaled=-1.32e-6`, `block_rel=-4.31e-5`, and **Ruiz-equilibrated `-0.171` (`-17.1%`)**.
  - `ruiz_sym_10`: **both** `CLARABEL_default` and `CLARABEL_1e-10` certified exact **`infeasible`** in `19` iters (`~1.0 s`). Deep `SCS_1e-10` (5,000 iters) still returned `optimal_inaccurate` (`unscaled=-5.13e-10`, **passing `-1e-9`**, while `block_rel=-1.54e-8` and `eq_rel=-7.40e-8` both catch it).
- **`C_5 @ sqrt(5)` tight controls (`12` solves in the 19-block `d=4` container):**
  - `raw_solver_eq_on` + `CLARABEL_1e-10` crashed **`3/3`** times (`SolverError`).
  - `ruiz_sym_10` + `CLARABEL_1e-10` had **`0/3`** crashes and cleanly certified `infeasible` at `delta=+1e-6` (`optimal_inaccurate` at `delta=0` with `eq_rel=-1.00e-8` and at `delta=-1e-6` with `eq_rel=+1.90e-7`).

## Tolerance Policy Confusion Matrix (`105` Infeasible / `30` Feasible `d=4` Solves)

| Policy | All Runs FP (`/105`) | `CLARABEL` All FP (`/70`) | `SCS` All FP (`/35`) | `ruiz_sym_10` + `CLARABEL` FP (`/14`) | `raw_eq_off` FP (`/21`) | Note |
|---|---:|---:|---:|---:|---:|---|
| A. `status == "optimal"` only | `20 (19.0%)` | `13 (18.6%)` | `7 (20.0%)` | `0 (0.0%)` | `13 (61.9%)` | Broken baseline |
| B. Unscaled `min_eig >= -1e-8` | **`48 (45.7%)`** | `30 (42.9%)` | `18 (51.4%)` | `2 (14.3%)` | `13 (61.9%)` | Worse than A (`bf58fc3d` blind spot) |
| C. Gate v8 (`optimal` + `unscaled >= -1e-9` + `raw_eq <= 1e-8`) | **`15 (14.3%)`** | `12 (17.1%)` | `3 (8.6%)` | `0 (0.0%)` | `9 (42.9%)` | Missed `3` `raw_eq_on` + `1` `block_scalar` (`un=-4.27e-13`, `eq=-7.90e-8`) |
| **D. Triple-Metric Equilibrated** | **`4 (3.8%)`** | **`2 (2.9%)`** | `2 (5.7%)` | **`0 (0.0%)`** | `1 (4.8%)` | All `4` residual FPs are `mixed_d4_tight_d1e-8` (effective margin `1e-13`) |

> **Note on feasible false-reject counts (`FN`):** Conservative rejections occurred mainly on `feas_inter_1e-4_d-1e-7` (true interior radius `1e-11 < tol_feas=1e-10` in float64) and `SCS` hitting `max_iters=2000` (`optimal_inaccurate`). Under `ruiz_sym_10 + CLARABEL_default`, `feas_mixed_d-1e-6` achieved `status="optimal"`, `unscaled=+7.70e-15`, `eq_rel=+1.18e-9`, `row_norm_eq=6.94e-18`, cleanly passing Policy D.

## Recommended Verification Tolerances (for Gate / Pod 3 / Pod 6 `d=4` Terwilliger Audits)

1. **Mandatory blind presolve equilibration:** `10`-iteration symmetric Ruiz congruence ($D_k Z_k D_k$, peak-normalized to `1`) per PSD block + $\ell_\infty$ row normalization on equalities. **Never** apply entrywise `svec` column Ruiz scaling.
2. **Primary solver:** `CLARABEL` with `tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, equilibrate_enable=True`. Treat `SCS` (`eps_abs=eps_rel=1e-10, max_iters=20000`) strictly as a cross-check (never as a solo feasibility/infeasibility certificate).
3. **Triple-metric PSD audit (ALL three must pass simultaneously):**
   - Unscaled absolute: $\lambda_{\min}(Z_k) \ge -10^{-9}$
   - Block-relative: $\lambda_{\min}(Z_k) / \max(\|Z_k\|_2, 10^{-300}) \ge -10^{-8}$
   - Ruiz-equilibrated relative: $\lambda_{\min}(D_k Z_k D_k) / \max(\|D_k Z_k D_k\|_2, 10^{-300}) \ge -10^{-8}$ *(tighten to `-1e-9` when certifying razor-thin `delta ~ 1e-8` separations; float64 resolution floor hit at `s*a^2*delta ~ 1e-13`)*
   - Always report backward-error floor $\text{dim}_k \cdot \varepsilon_{\text{f64}} \cdot \|Z_k\|_2$.
4. **Equalities & gap:** both raw and **row-normalized** max equality residual $\le 10^{-8}$; duality gap $\le 10^{-7}$; `CLARABEL` vs `SCS` objective agreement $\le 10^{-6}$.
5. **Upper-bound certification:** apply rigorous unscaled eigenvalue shift $t_{\text{cert}} = t + \max(0, -\lambda_{\min}(Z_k)) + \text{dim}_k \varepsilon_{\text{f64}} \|Z_k\|_2$.

## Proved / Exact / Numerical / Killed

- **Proved / exact:** `3×3` non-congruent Ruiz PSD-breaking counterexample; exact `B_4` orbit histogram on `Z_7^4` (`35` orbits, `30` in `Nbar(0)`, ratio `192:1`); exact `19`-block `d=4` Schur-Weyl dimensions (`sum_n=507`, `sum_tri=10,491`); exact feasibility/infeasibility sign invariance under positive scalar + diagonal congruence.
- **Numerical:** All `135 + 6 + 12 = 153` solver runs, crash counts, spread reductions, `bf58fc3d` triple-metric re-audit, and confusion matrix rates above.
- **Killed (audit anti-pattern):** Relying on `CLARABEL` internal equilibration alone on unscaled `d=4` Terwilliger-sized SDPs (`8/18` crashes, `0/14` infeas certs), turning equilibration off (`10/14` CLARABEL false `"optimal"`), checking only unscaled `min_eig >= -1e-8` (`45.7%` FP) or `-1e-9` (`14.3%` FP), or applying entrywise `svec` Ruiz scaling.
