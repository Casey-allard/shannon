# Chunk 27 Synthesis — Dual-Frontier First-Principles Program for $\Theta(C_7)$

- **Date:** 2026-12-23
- **Gamma Verification:** `OVERALL: PASS | failed=[]` (`0.339 s`, single-threaded, zero shared code)
  - Alpha `results.json` SHA-256: `eb8974c97a96292ca3d581f6903cae0bed9fc56d9385351ff92290c279471d39` (`7.853 s`)
  - Beta `results.json` SHA-256: `e271ded233df82def13a2d71c8930445e600fbd325bffb335842d8c01b90c8e6` (`33.942 s`)
- **Corridor:** `3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`

---

## 1. Program Alpha — Galois-Unit AM–GM + Lovász Floor & `d = 5` Matrix-Free `Q_5 = 0`

### 1.1 Exact Galois Orbits, `N(O)` Integrality & Lovász Spectral Defect (`d = 2..5`)
- Closed-form orbit counts verified exactly across `d = 2..5`: Type-1 (`1` pair in `B_0`, `2` in shadow) = `(5^d - 2·3^d + 1)/2`, Type-2 (`2` pairs in `B_0`, `1` in shadow) = `(3^d - 1)/2`, Type-0 (`S_3(d)`) = `(7^d - 3·5^d + 3·3^d - 1)/6`.
- Exact algebraic-integer norm `N(O) = |F(ξ)|² |F(2ξ)|² |F(3ξ)|² ∈ Z_{>=0}` holds to `<= 3.13e-14` relative error on `C_7^5_M367` (`3.27e-14` independent `fftn` check in Gamma).
- **Zero `N = 0` orbits anywhere in `d = 2..5`:** `0/8` (`C_7^2_opt_10`), `0/57` (`C_7^3_M33`), `0/400` (`C_7^4_M108`), `0/2,801` (`C_7^5_M367`, where only `6` orbits are units `N=1`: `1` Type-0, `4` Type-1, `1` Type-2).
- Exact Lovász spectral defect `sum_{B0_nz} K_Lov(ξ) |F(ξ)|² == 7^d M (1 - M/vartheta^d)` holds to `<= 7.16e-15` relative error on `C_7^5_M367`.

### 1.2 Analytic AM–GM + Lovász Coupling Floor
| Code | `d` | Type-1 `N>=1` shadow ratio | Joint `N>=1` shadow ratio | Emp Type-1 `E[N^{1/3}]` | Emp Type-1 `K_Lov`-wt `E[N^{1/3}]` | Emp Type-1 shadow ratio |
|---|---:|---:|---:|---:|---:|---:|
| `C_7^2_opt_10` | 2 | `0.077020` | `0.274673` | `5.0129` | `5.0129` | `0.386097` |
| `C_7^3_M33` | 3 | `0.032443` | `0.065974` | `10.5749` | `9.1908` | `0.298179` |
| `C_7^4_M108` | 4 | `0.013335` | `0.019353` | `30.9727` | `28.5975` | `0.381338` |
| `C_7^5_M367` | 5 | `0.004987` | `0.006257` | `81.7450` | `70.6176` | `0.352166` |

- **Exact diagnostic obstruction:** Using only `N(O) >= 1`, `C_1 ~ (s_0 + s_1 + s_2)^d = 5.485375^d` while `A^{1/3} B^{2/3} ~ (7·theta_LB)^d = 22.811885^d` (exponential decay base `0.240461` per coordinate; staying `O(1)` requires `E[N^{1/3}]` growth base `>= 4.1587`, whereas typical Parseval energy scales as `theta_LB ≈ 3.2588`).
- Yet on real codes, the **empirical Type-1 AM–GM ratio stays flat at `0.30–0.39`** across `d = 2..5` (`gm_T1 = 55,900.73` at `d = 5`).

### 1.3 Matrix-Free `rfftn` `d = 5` `Q_5 = 0` Ceiling (`16,807` verts, `13,682` real vars)
- Finite-diff gradient max rel err: `2.55e-10` on both modes.
- **`max Phi_box(Q_5 = 0) = 0.025938`** (`Q_5 = 5.35e-15`, `max_B0_leak = 9.09e-18` verified independently by Gamma).
- **`max Phi_both(Q_5 = 0) = 0.026027`** (`Q_5 = 1.84e-14`); on all 6 restarts, `Phi_box == Phi_both`, proving the `2^5`-clique bound is completely inactive on `Q_5 = 0` while box positivity `x >= 0` collapses the ceiling straight down toward `c = (vartheta/7)^5 = 0.023915`:
  - `d=2`: `0.3502`
  - `d=3`: `0.2291`
  - `d=4`: `0.0603` (`1.196× c`)
  - **`d=5`: `0.0259` (`1.085× c`)** (`0.0260` = `1.088× c` best restart across both modes).

---

## 2. Program Beta — `P_lambda` Corridor Perturbation & `H_8` Pullback Audit

- Across `11` `lambda ∈ [0, 1]`, raw `CLARABEL` `Z_2` asymmetry is `<= 2.65e-5` (consistent with `sqrt(tol_gap) ≈ 3.16e-5` under log-barrier strong concavity), symmetrized with `< 1e-8` objective delta, and `max TH duality err = 1.65e-9`.
- Linear convex-combination perturbation `b_7(eps; lam) = (1-eps) b*_TH + eps·b*_STAB` paired with minimal `delta_duality_min(eps)`:
  - At `lambda = 1/7` alone, `C_7 x Cbar_7` is strictly slack (`0.9921` at `eps=0.05`, `0.9864` at `eps=0.10`, `0.9794` at `eps=0.20`), and `H_8` pullback, `H_8 x Cbar_7`, and `H_8 x Hbar_8 (1/3)` all remain `= 1.000000`!
  - **Exact kill boundary (`lambda = 0.02`, near `P_6`):** EVERY tested `eps > 0` fails `C_7 x Cbar_7 (0.02, 0.02) <= 1` (`1.000028` at `eps=0.05`, `1.000083` at `eps=0.10`, `1.000143` at `eps=0.15`, `1.000194` at `eps=0.20`, `1.000233` at `eps=0.25`), and `eps >= 0.20` also breaks `C_7^2 (0.02)` (`1.000215` at `eps=0.20`, `1.004909` at `eps=0.25`).
  - Both `eps = 0.10` and `eps = 0.20` (`C_7 x Cbar_7` `14`-diagonal + MILP at `1/7`, MILP at `0.02`, `C_7^2` MILP at `0.02`, `H_8` pullback validity, and `P_lambda` duality slack `0.0`) were independently verified by Gamma.

---

## 3. Proposed Chunk 28 (Single-Threaded, `< 40 MB` RAM)

1. **Alpha — Analytical `d → ∞` Proof Mechanism for `Phi_box(Q_d = 0) → c` & `d = 6` Witness Check (`Q_6 = 0`):**
   - Look at `max Phi_box(Q_d = 0) / c`: `d=4` gives `1.196×`, `d=5` gives **`1.085×`** (`0.0259` vs `0.0239`). If `Phi_box(Q_d = 0) < (theta_LB / 7)^d`? Wait: `(3.25884/7)^5 = 0.02186 < 0.023915 < 0.02594`, so check **`(Phi_box(Q_d=0))^{1/d}`**: `d=2: 0.5918`, `d=3: 0.6119`, `d=4: 0.4956`, `d=5: 0.4810` (vs `vartheta/7 = 0.47395` and `theta_LB/7 = 0.46555`!).
   - Directly test (a) the exact dual LP / entropy lower bound on `max_{g ∈ B_{>=1}, Q_d(g)=0, c+g >= 0} ||g||_2^2` to see whether `Phi_box(Q_d=0)` is provably `<= c · (1 + o(1))` (or even `<= 1.001·c` at `d=6`?), AND (b) inspect the structure of the `d=4, 5` extremal `Q_d=0` box witnesses (their `min g`, `max g`, support distribution, and why `Phi_box` equals `Phi_both`).
   - Also check the **exact dual certificate** for `Q_d(g) = 0` under `x = c + g >= 0` vs real `C_7^{2..7}` codes' `Q_d` decay!
2. **Beta — Non-Linear / `P_6`-Pinned `P_lambda` Boundary Perturbation (Breaking the `lambda = 0.02` Bottleneck):**
   - Chunk 27 proved that linear interpolation `b_7(eps; lam) = (1-eps)b*_TH + eps·b*_STAB` works at `lambda = 1/7` (`0.9864`), works on `H_8`, and works on `C_7^2` up to `eps=0.15`, failing **ONLY** near `lambda → 0^+` (`lambda = 0.02`, the `P_6` boundary!).
   - Test a **non-linear `lambda`-weighted perturbation** `eps(lambda) = eps_0 · f(lambda)` vanishing as `lambda → 0` (e.g., `f(lambda) = (4·lam·(1-lam))^p` or `lambda^p`, keeping `P_6` and `e_7` strictly pinned at `b*_TH`!), with corresponding `delta(lambda)`! Verify whether ANY smooth boundary-pinned perturbation `(b_7, b_cb7)` stays valid on `101×101` `C_7 x Cbar_7`, `C_7^2`, `H_8` pullback, `H_8 x Cbar_7`, `H_8 x Hbar_8`, `H_8 x C_7`, AND satisfies `P_lambda` duality across all `lambda ∈ [0, 1]` while hitting `phi_7 < vartheta(C_7)` and `phi_cb7 <= sqrt(5)`.
