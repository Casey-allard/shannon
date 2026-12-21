# p6_w03 — Dual-Solver `CLARABEL` vs `SCS` Cross-Check & Residual-Overshoot Audit

- **Pod:** `pod6_redteam`
- **Status:** `numerical` (reusable solver-soundness audit helper; **not** a $\Theta(C_7)$ candidate)
- **Runtime:** `57.57 s` under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`
- **Environment:** Python `3.15.0`, `numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `scs 3.4.0`
- **Closest Obstruction Buckets:** `[3, 20, 27]` (Lovász $\vartheta$ is closed in Bucket 3; used here purely as an exact-ground-truth SDP benchmark, not proposed to beat $\vartheta(C_7)$.)

## Files

- [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w03/script.py) — reusable CLI + importable helper exposing:
  - `solve_lovasz_primal(A, solver_name, solver_opts)`
  - `solve_lovasz_dual(A, solver_name, solver_opts, fixed_t=..., scale_factor=...)`
  - `crosscheck_graph(A, label, exact_val, ...)`
  - `audit_psd_witness(block_min_eigs, max_eq_residual, solver_status, ...)`
  - `stress_test_infeasible_dual(A, label, exact_val, deltas)`
  - `stress_test_scale_disparity(A, label, exact_val, scales, delta)`
  - `reaudit_bf58fc3d_artifact()` (read-only audit of commit `bf58fc3d`'s `npa2_sdp.json`)
- [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w03/output.json) — full numerical report across all 6 graphs, algebraic identity checks, `bf58fc3d` re-audit, infeasible fixed-$t$ suite, and scale-disparity suite.
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w03/submission.json) — structured submission record.

## What Was Tested & Key Exact Numbers

### 1. Six Benchmark Lovász SDPs (`C_5, C_7, Cbar_7, C_5^2, C_7^2, G_27`)

Primal and dual forms solved with `CLARABEL` (`tol=1e-10`) and `SCS` (`default`, `1e-8`, `1e-10`):

| Graph | $n, m$ | Exact $\vartheta$ | `CLARABEL` Dual err / `min_eig` / status | `SCS_default` Dual err / `min_eig` | `SCS_1e-8` Dual err / `min_eig` | `SCS_1e-10` Dual err / `min_eig` |
|---|---|---|---|---|---|---|
| `C_5` | `5, 5` | `2.236067977499790` | `+1.502e-11` / `-7.563e-12` / `optimal` | `-4.183e-08` / `-4.750e-08` | `+1.449e-10` / `+7.590e-11` | `+1.449e-10` / `+7.590e-11` |
| `C_7` | `7, 7` | `3.317667207394096` | `+1.688e-12` / `-3.762e-11` / `optimal` | `-4.730e-05` / `-7.800e-05` | `+3.291e-10` / `+1.902e-10` | `-1.157e-12` / `-2.558e-12` |
| `Cbar_7` | `7, 14` | `2.109916264174742` | `+2.711e-11` / `-3.515e-12` / `optimal` | `+7.064e-06` / `-4.448e-06` | `+5.773e-15` / `-5.314e-15` | `+5.773e-15` / `-5.314e-15` |
| `C_5^2` | `25, 100` | `5.000000000000000` | `+4.259e-10` / `-1.633e-10` / `optimal_inaccurate` | `-6.212e-10` / `-2.314e-09` | `-6.212e-10` / `-2.314e-09` | `-5.329e-15` / `-3.607e-14` |
| `C_7^2` | `49, 196` | `11.006915699018139` | `+1.736e-08` / `-3.157e-09` / `optimal_inaccurate` | `-4.638e-09` / `-8.784e-09` | `-4.638e-09` / `-8.784e-09` | `+3.375e-14` / `-7.242e-14` |
| `G_27` | `27, 135` | `9.000000000000000` | `+3.059e-10` / `+1.259e-11` / `optimal` | `-3.722e-09` / `-6.505e-09` | `-3.722e-09` / `-6.505e-09` | `+2.842e-14` / `-3.307e-15` |

- **Raw residual overshoots across the 6 benchmarks:** `17` solves reported `optimal` or `optimal_inaccurate` with `min_eig` below the IEEE-754 backward-error floor (including `C_7/CLARABEL/dual`, `C_5^2/CLARABEL/dual`, `C_7^2/CLARABEL/dual`, and `SCS` raw duals falling strictly below exact $\vartheta$ on `C_5, C_7, C_5^2, C_7^2, G_27` at default tolerance and on `C_5^2, C_7^2, G_27` even at `eps=1e-8`).
- **Complement duality check (`C_7 * Cbar_7 - 7`):** raw `SCS_default` gives `-7.637e-5` (violates complement duality!); raw `SCS_1e-10` gives `-2.421e-12`. After shifting $t \mapsto t + \max(0, -\lambda_{\min}(Z)) + n\varepsilon_{\text{mach}}\|Z\|_2$, **100%** of `CLARABEL` and `SCS` dual upper bounds satisfy $t_{\text{cert}} \ge \vartheta_{\text{exact}}$ (and shifted `C_7 * Cbar_7 >= 7` in every profile).

### 2. Re-Audit of the `bf58fc3d` `m=11` SCS Pseudo-Witness (Read-Only)

- `p = 0.0005` (`SCS`, `eps=1e-8`, `status="optimal"`): `E_triv min_eig = -1.9203529896092504e-09`, `E_triv max_eig = 2.9761929062077638e-08`, equality residual `3.8238e-13`. Verdict: **`RESIDUAL_OVERSHOOT_BF58FC3D_MODE`**.
- `p = 0.001` (`SCS`, `eps=1e-8`, `status="optimal"`): `E_triv min_eig = -1.5273637837772818e-08`, `E_triv max_eig = 2.396736337096347e-07`, equality residual `1.6532e-12`. Verdict: **`RESIDUAL_OVERSHOOT_BF58FC3D_MODE`**.
- **Scale-disparity finding:** `|min_eig| / max_eig` on `E_triv` is **`6.45%`** at `p=0.0005` and **`6.37%`** at `p=0.001` (both `min_eig` and `max_eig` scale by $\approx 8\times = 2^3$). Comparing `-1.92e-9` only against an unscaled `1e-8` tolerance hides a >6% relative PSD violation.
- Full `540×540` matrix check (`full_L_540 min_eig = -1.920352989609279e-09`) is likewise flagged as **`RESIDUAL_OVERSHOOT_BF58FC3D_MODE`**.
- `CLARABEL` scaled `p=0.001` (`status="optimal_inaccurate"`, `B2_triv min_eig = -1.0896e-6`) is flagged as **`RESIDUAL_OVERSHOOT`**.

### 3. Provably Infeasible Fixed-$t$ Dual Stress Test ($t = \vartheta - \delta$, $\delta > 0$)

For $\delta > 0$, $(\vartheta - \delta)I + Y - J \succeq 0$ is **strictly infeasible**.

- **`SCS` returned `status="optimal"` (false feasibility) on `12` infeasible instances** (`0` for `CLARABEL` at unit scale), and never returned `infeasible` on any $\delta \in [10^{-9}, 10^{-4}]$:
  - `C_7`, $\delta = 10^{-9}$: `SCS_1e-8` and `SCS_1e-9` both returned `optimal` in `50` iters with `min_eig = -1.742e-09` (`RESIDUAL_OVERSHOOT_BF58FC3D_MODE`).
  - `C_7`, $\delta = 10^{-8}$: `SCS_1e-8` returned `optimal` in `50` iters with `min_eig = -1.349e-08` (`RESIDUAL_OVERSHOOT_BF58FC3D_MODE`).
  - `C_7^2`, $\delta = 10^{-9}$: `SCS_1e-8` returned `optimal` in `75` iters with `min_eig = -2.908e-09` (`RESIDUAL_OVERSHOOT_BF58FC3D_MODE`).
- **`CLARABEL`** correctly certified `infeasible` on `C_7` for $\delta \in \{10^{-4}, 10^{-6}, 10^{-7}\}$, `infeasible_inaccurate` at $10^{-8}$, and `optimal_inaccurate` (never `optimal`) at $10^{-9}$ and on `C_7^2` for $\delta \in \{10^{-6}..10^{-9}\}$; however, `CLARABEL_1e-10` threw `SolverError` on `C_7^2` at $\delta = 10^{-4}$ while `CLARABEL_default` certified `infeasible` in `11` iterations.

### 4. Scale-Disparity Masking Stress Test (`C_7^2`, $\delta = 10^{-6}$, Scaled LMI $s Z \succeq 0$)

Mimicking NPA-2's block scale disparity (`p=5e-4` vs `M00=1`), multiplying the infeasible `delta=1e-6` LMI by $s \in \{10^{-3}, 10^{-4}, 10^{-6}\}$ causes **both** solvers to falsely report `status="optimal"` (`7` false-optimal cases):
- `s = 1e-3`: `CLARABEL_default` (`unscaled=-1.374e-6, scaled=-1.374e-9`) and `SCS_1e-8` (`unscaled=-2.908e-6, scaled=-2.908e-9`) both report `optimal`.
- `s = 1e-4`: `CLARABEL_default` and `SCS_1e-8` both report `optimal` (`CLARABEL_1e-10` throws `SolverError`).
- `s = 1e-6`: **all three** (`CLARABEL_default`, `CLARABEL_1e-10` with `unscaled=-1.373e-6, scaled=-1.373e-12`, and `SCS_1e-8`) report `optimal`.

## What Is Proved vs Numerical vs Killed

- **Proved (standard duality, verified numerically):** Dual-shift upper-bound certification $t_{\text{cert}} = t + \max(0, -\lambda_{\min}(Z)) + n\varepsilon_{\text{mach}}\|Z\|_2$ turns any approximate dual $Y$ with zero non-edge/diagonal residual into a valid upper bound $\ge \vartheta(G)$.
- **Numerical:** All solver timings, iteration counts, eigenvalue residuals, and the `17` / `12` / `7` overshoot counts above.
- **Killed (gate anti-pattern):** Trusting `prob.status == "optimal"` (from either `SCS` or unnormalized `CLARABEL`) or checking only unscaled absolute `min_eig >= -1e-8` is unsafe for certifying feasibility of tight or small-scale PSD blocks (e.g., `bf58fc3d` `E_triv` where `-1.92e-9` is `-6.45%` of `max_eig`). Pod 6 audits must check **both** absolute and block-relative `min_eig`, cross-check `CLARABEL` vs `SCS`, and apply explicit eigenvalue shifting for upper-bound certificates.
