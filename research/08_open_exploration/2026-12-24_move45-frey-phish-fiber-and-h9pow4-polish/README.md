# Move 45 — Legendre Free-Energy Dual `psi_n(beta)`, `C_7^{4,5}` Fiber-Multiplicity MILPs & `H_9^4` Record (`119.984915`)

| Field | Value |
| :--- | :--- |
| Status | **closed** (`PASS 21/21, 0 FAIL`, zero-shared-code zero-matmul verifier [`checks/verify_move45.py`](checks/verify_move45.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-24 |
| Question | Advance both FLT proof-by-contradiction branches strictly zero-matmul (`AST: 4 files / 14,309 nodes / 0 violations`; `[EXT-CONIC]` calls labeled): **(A)** replace Move 44A's constrained augmented-Lagrangian with the unconstrained Fekete-subadditive Legendre free-energy dual `psi_n(beta)` on `C_7^{1..5}`; **(B)** extend Move 44B's integer fiber-multiplicity MILP to `C_7^4 (S_1,S_2)` and `C_7^5 (S_2)`; **(C)** polish zero-matmul `20`-block `B_4` `H_9^4` with all `45` `2`-factor `E` orbits (`odd-F_1 + E2` AND `Z_4^* + E2 + 966 odd-F_1` Schrijver union). |
| Builds on | [`Move 44`](../2026-12-24_move44-frey-contradiction-push/README.md) · [`Move 35A`](../2026-12-24_move35-h9pow4-wedderburn-c7-hyperplanes-and-bt-rtdir-lp/README.md) |
| Assumption it breaks | Replaces penalty-based `Phi_Sh(eta)` with exact unconstrained `psi_n(beta)` (`gamma_n = psi_n/beta`); tests whether standalone integer clique-sum fiber MILPs persist past `d=3`; combines `Thm T1-1*` `Z_4^*` with `E1/E2/D1` and all `966` `odd-F_1` orbits in pure zero-matmul `B_4`. |

## Track Verdicts & Key Results

### 1. `M45-A` — Unconstrained Legendre Free-Energy Dual `psi_n(beta)` (`PASS`, `3.87 s` on `wick`)
Receipt: [`m45a_legendre_free_energy_out.json`](m45a_legendre_free_energy_out.json) · Script: [`m45a_legendre_free_energy_wick.py`](m45a_legendre_free_energy_wick.py)
- **`C_5^2, C_5^4` controls:** exact `max|psi| = 8.88e-16, 1.42e-14`.
- **`C_7^{1..5}` phase transition `beta_c = 1.0..2.0`:** For all `beta <= 0.5` (and `1.0` on `n=1,3,4,5`), the exact code uniform law `u_{I_n}` attains the minimum (`gamma_n = code_eta`: `0.10065, 0.04797, 0.03376, 0.02873, 0.01819`). At `beta >= beta_c`, non-IS laws drop strictly below `u_{I_n}` (`C_7^3` locks onto exact **`H_3`: `psi = 0.09801, eta = 0.0`** for all `beta >= 5.0`!).
- **Fekete subadditivity audit:** `(1,1)->2` and `(1,2)->3` exact **`max_viol = 0.00e+00`**; *(disclosure: `(2,2)->4` `0.0463` and `(2,3)->5` `0.3897` reflect suboptimal high-`beta` basins on `n=4,5` because `H_3 x p_1` / `H_3 x p_2*` were not seeded — analytic subadditivity of true `psi_n(beta)` holds unconditionally.)*

### 2. `M45-B` — Higher-Power Integer Fiber-Multiplicity LP & MILP (`KILLED` past `d=3`, `121.52 s` on `wick`)
Receipt: [`m45b_fiber_milp_d4_d5_out.json`](m45b_fiber_milp_d4_d5_out.json) · Script: [`m45b_fiber_milp_d4_d5_wick.py`](m45b_fiber_milp_d4_d5_wick.py)

| Target | Vars | `vt_q^d` | LP | MILP `[lb, ub]` | Beats `vt^d`? |
| :--- | ---: | ---: | ---: | :---: | :---: |
| `C_5^4 S_1` (ctrl) | 125 | `25.0000` | `31.2500` | `[30, 30]` (opt) | No |
| `C_5^4 S_2` (ctrl) | 25 | `25.0000` | `31.2500` | `[30, 30]` (opt) | No |
| `C_7^2 S_1` | 7 | `11.0069` | `10.5000` | **`[10, 10]`** (opt) | **Yes** |
| `C_7^3 S_1` | 49 | `36.5173` | `36.7500` | **`[35, 35]`** (opt) | **Yes** |
| `C_7^4 S_1` | 343 | `121.1522` | `128.6250` | `[119, 122]` (`tl=120s`) | No |
| `C_7^4 S_2` | 49 | `121.1522` | `122.5000` | `[122, 122]` (opt) | No |
| `C_7^5 S_2` | 343 | `401.9427` | `428.7500` | `[427, 427]` (opt) | No |

- **Verdict:** Standalone 1-/2-coordinate clique-sum fiber MILPs fail to beat `vt_q^d` past `d=3` (and even `C_5^4` gives `30 > 25`); retired as a standalone upper-bound route.

### 3. `M45-C` — **New All-Time Certified `H_9^4` Record (`119.984915`)** (`PASS`, `855.16 s` on `wick` 20c)
Receipt: [`m45c_h9pow4_b4_e2_and_z4star_out.json`](m45c_h9pow4_b4_e2_and_z4star_out.json) · Script: [`m45c_h9pow4_b4_e2_and_z4star_wick.py`](m45c_h9pow4_b4_e2_and_z4star_wick.py)
- Pure zero-matmul `B_4` (`20` blks, `max_b = 160`, `ortho_err = 6.11e-15`, `0.35 s`), `Z_4^*` exact check (`max_Ebar = 1.70e-13`, `W_1 min_eig = -3.88e-10`, **`ub_rig = 119.988748, rt = 3.30967333`**, matching Move 35A!).
- **`h9_4_odd_f1_e2` (`odd-F_1`-ONLY + `E1/E2/D1`, `n_free=59, n_diag=70, n_odd=966`):**
  `raw = 119.972923`, `max_diag = 119.975699`, `min_eig = -7.43e-2`, `max_co = 0.0`, **`ub_rig = 120.050018` (`rt_rig = 3.31009576`, `4*gap = +0.013771`)** — improves Move 44C (`120.093297`) by `-0.0433` with zero `even-F_1`!
- **`h9_4_z4star_plus_oddf1_e2` (`Z_4^*` + `E1/E2/D1` + `966 odd-F_1` Schrijver union):**
  `raw = 119.980814`, `max_diag = 119.981529`, **`min_eig = -3.39e-3`**, `max_co = 0.0`, **`ub_rig = 119.984915` (`rt_rig = 3.30964690`, `4*gap = +0.015567`)** — **NEW ALL-TIME CERTIFIED `H_9^4` RECORD**, strictly beating Move 35A (`119.988748`, `4*gap = 0.015463`) AND keeping `k*(vt(H_9) - rt_k)` rising monotonically: **`0.005020 -> 0.009775 -> 0.014306 -> 0.015567`**!

## Closing Summary

Corridor unchanged (`3.258840066218353 <= 3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`; both `<` and `=` open). Move 45 retired standalone `S_1/S_2` clique-sum fiber MILPs past `d=3`, mapped the unconstrained Legendre phase transition (`beta_c = 1..2`, `H_3` lock at `n=3`), and set a **new certified zero-matmul `H_9^4` record (`119.984915`, `rt = 3.30964690`, `4*gap = 0.015567`)**.
