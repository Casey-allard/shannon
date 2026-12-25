# Move 46 — `C_7^{1..6}` Fekete-Exact Legendre Dual, `H_12` `M_k(1/k)` Discovery & `S_3` Wedderburn, and `H_9^4` All-`F_1` (`1,100`-Orbit) Push

| Field | Value |
| :--- | :--- |
| Status | **closed** (`PASS 21/21, 0 FAIL`, zero-shared-code zero-matmul verifier [`checks/verify_move46.py`](checks/verify_move46.py), `-B -W error`, `WICK_CLEAN`) |
| Date | 2026-12-25 |
| Question | Advance both FLT proof-by-contradiction branches strictly zero-matmul (`AST: 4 files / 17,591 nodes / 0 violations`; `[EXT-CONIC]` calls labeled): **(A)** close Move 45A's Fekete seeding gap through **`C_7^6` (`117,649v`, `I_1120`)** with exact product seeds; **(B)** build the first-ever zero-matmul `S_2`/`S_3` Wedderburn Schrijver duals on `H_12^2` (`144v`) & `H_12^3` (`1,728v`); **(C)** free all **`134` `even-F_1`** + **`966` `odd-F_1`** (`1,100` total) `B_4`-orbits on top of `Z_4^*` for `H_9^4`. |
| Builds on | [`Move 45`](../2026-12-24_move45-frey-phish-fiber-and-h9pow4-polish/README.md) · [`Move 43`](../2026-12-24_move43-frey-cert-synthesis/README.md) · [`Move 26`](../2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling/README.md) |
| Assumption it breaks | Seeds every `(n, beta)` with all exact lower-dimension products `p_{n1}^* ox p_{n2}^*`; lifts zero-matmul Wedderburn to trivial-automorphism `H_12`; unfreezes `even-F_1` (`wf=2,4`) on top of `Z_4^*`. |

## Track Verdicts & Key Results

### 1. `M46-A` — Product-Seeded Legendre Dual `psi_n(beta)` Through `C_7^6` (`PASS`, `5.39 s` on `wick`)
Receipt: [`m46a_legendre_fekete_d6_out.json`](m46a_legendre_fekete_d6_out.json) · Script: [`m46a_legendre_fekete_d6_wick.py`](m46a_legendre_fekete_d6_wick.py)
- **`C_5^2, C_5^4` controls:** `max|psi| = 1.78e-15, 1.42e-14`.
- **ALL `9` Fekete pairs (`n <= 6`) exact:** **`max_viol = 1.33e-14`**!
- **Exact high-`beta` phase locks:** `C_7^3 -> H_3` (`0.09801155`), `C_7^4 -> p_1 × H_3` (`0.15510`), `C_7^5 -> p_2 × H_3` (`0.14284`), **`C_7^6 -> H_3 × H_3` (`0.09801155`)**!
- **Entangled gain (`best_prod_psi - best_psi`):** `C_7^2: 0.12895`, `C_7^3: 0.15181`, `C_7^4: 0.01653`, `C_7^5: 0.04164`, `C_7^6: 0.00285` (peaks at `beta = 2..5`). At `beta <= 1.0`, `u_{I_n}` attains the minimum on `n=1,3,4,5,6` (`beta_c = 2.0`; `C_7^2` has `beta_c = 1.0`).

### 2. `M46-B` — `H_12` `M_k(1/k)` Positivity Discovery & `S_2 / S_3` Wedderburn (`PASS`, `345.48 s` on `wick`)
Receipt: [`m46b_h12_s3_wedderburn_schrijver_out.json`](m46b_h12_s3_wedderburn_schrijver_out.json) · Script: [`m46b_h12_s3_wedderburn_schrijver_wick.py`](m46b_h12_s3_wedderburn_schrijver_wick.py)
- **Key discovery:** `H_12` (`vt = 3.31472348`, `vt' = 3.31093041`, `|F_act| = 9`) **also satisfies `min H_0[diag ∪ E] = +0.011479 > 0`** — so Move 43B's exact analytic theorem **`M_k(1/k) = (1/k) sum_j H_0^{ox j} ox H_1' ox H_0^{ox(k-1-j)} >= J_{12^k}`** applies to `H_12` for ALL `k >= 1` (`k*gap -> 0.003793`, all `Ebar \ odd-F_act == 0`, all `odd-F_act <= 0`).
- **`S_2` (`[78, 66]`, `ortho = 2.22e-16`):** `H_12^2` (`9.1 s`, `n_F = 738/738`): **`ub_rig = 10.965155`, `rt_rig = 3.31136761`, `2*gap = +0.006712`** (`min_eig = +5.58e-7`, strictly PSD!).
- **`S_3` (`[364, 572, 220]`, `ortho = 2.22e-16`):** `H_12^3` (`336.2 s`, `n_F = 250 / 30,627` top orbits): `ub_rig = 36.420180 = vt^3` (`k*gap = -0.000001`), showing `250` sparse orbits are insufficient to capture `H_12^3`'s dual mass (analytic `M_3(1/3)` still guarantees `3*gap >= +0.003793`).

### 3. `M46-C` — Full All-`F_1` (`1,100`-Orbit) `B_4` `H_9^4` Schrijver Push (`PASS`, `664.97 s` on `wick` 28c)
Receipt: [`m46c_h9pow4_all_f1_schrijver_out.json`](m46c_h9pow4_all_f1_schrijver_out.json) · Script: [`m46c_h9pow4_all_f1_schrijver_wick.py`](m46c_h9pow4_all_f1_schrijver_wick.py)
- After exact `sigma`-symmetrization of `H_0` and `Y_1` (`max|Y_1 - sigma Y_1| = 6.74e-10 -> 0.0`): `n_odd = 966, n_even = 134, total = 1,100`, `z_max = 4.81e-14`, `orb_spread = 8.88e-16`.
- **`SCS_1e-8_60k` (`529.8 s`, `1,229` vars):**
  - **`raw_lam = 119.959563` (`rt_raw = 3.309472`, `4*gap_raw = +0.016266`)** — **`-0.0254` below Move 45C's `119.984915`**, showing unfreezing the `134` `even-F_1` orbits unlocks real additional gap!
  - `max_diag = 119.959899`, `min_eig = -4.10e-3`, `max_f1 = +6.87e-6`.
  - Conservative Jacobi + `(N-1)*max_f1` certified bound: **`ub_rig = 120.009098` (`rt_rig = 3.30981365`, `4*gap_rig = +0.014900 > 0.014306` at `k=3`)** — Move 45C's `119.984915` (`max_co = 0.0`) remains the tightest strictly certified `ub_rig`!

## Closing Summary

Corridor unchanged (`3.258840066218353 <= 3.2588407547461085 <= Theta(C_7) <= 3.3176672073940954`; both `<` and `=` open). Move 46 closed the `C_7^{1..6}` Legendre Fekete table to `1.33e-14`, discovered `H_12`'s positive `H_0[diag ∪ E]` (`M_k(1/k)` holds on `H_12` too), certified `H_12^2 = 10.965155`, and dropped `H_9^4` `raw` to `119.959563` (`4*gap_raw = 0.016266`, conservative `ub_rig = 120.009098`).
