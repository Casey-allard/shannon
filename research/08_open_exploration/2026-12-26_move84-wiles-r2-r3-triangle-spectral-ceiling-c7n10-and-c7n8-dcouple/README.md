# Move 84 — Exact $\mathbb{Q}(c)$ 2D $(R_2, R_3)$ Independent-Set Triangle, Certified PF Through $C_7^{10}$ (`I_{134705}`), Unconstrained $R_2$ Plateau, and $C_7^8$ (`5.76M`) Coupled Pareto

- **Status:** `CLOSED — PASS 5/5` (`AST = 18,979` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)
- **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)
- **Full Proof Note:** [`PROOF_NOTE_M84.md`](PROOF_NOTE_M84.md)
- **Independent Verifier:** [`checks/verify_move84.py`](checks/verify_move84.py) (`OVERALL: PASS 5/5`)

## Broken Assumption
Move 83 proved exact all-$n$ KKT for `M82-CEIL` and derived the 1-rescue formula on independent sets, but did not yet formulate the exact $\mathbb{Q}(c)$ 2D $(R_2, R_3)$ triangle (where $(\bar{\nu}_0, \bar{\nu}_1, \bar{\nu}_2, \widetilde{E}_{B_1})$ are all exact affine functions of $(R_2, R_3)$), certify via Perron-Frobenius whether $\max_{\Delta(I)} R_2$ and $\max_{\Delta(I)} \bar{\nu}_0$ stay strictly below the Lovász apex through $C_7^{10}$ (`I_{134705}`), test unconstrained $\max_{\Delta(\mathbb{Z}_7^n)} R_2$ across `n = 1..6`, nor measure `d_couple` on $C_7^8$ (`5.76M`) inside the true Wiles gap (`δ = 0.015`).

## Headline Verified Results
1. **`Thm 84-1a` (Exact Zero-Float $\mathbb{Q}(c)$ Triangle & KKT):**
   - Exact Lovász apex: $R_2^* = -2 + 2c = 1.6038754716$, $R_3^* = 4c - 2c^2 = 0.7137917358$ ($R_2^* + R_3^* = \vartheta_7 - 1$, $R_3^*/R_2^* = 1 - u_1$).
   - Exact `M82-CEIL` apex truncation `T1`: $R_2 = 1.510003$, **`nu_0 = (2c + c^2)/7 = 0.978694`** (`-0.021306` below `1`).
   - Exact unconstrained $C_7^1$ $\max R_2 = 2 - u_1 = 1 + 1/u_2 = 1.4450418679$ (`4/4 == 0`, `3/3 < 0`, 3D tangent Hessian SPD in exact $\mathbb{Q}(c)$).
   - Linear implication: any all-$n$ bound $R_2 \le R_2^{\max} < R_2^*$ implies $\bar{\nu}_0 \le (1 + 2u_1 + (1 - u_1 + u_1^2) R_2^{\max}) / \vartheta_7 < 1$.
2. **`Thm 84-1b` (Odd-Cycle Jump & $C_7^{1..4}$ Frontier):** Unconstrained $R_2$ jumps `+0.1243` on $C_5$ (hits apex `1.236068`), `+0.0244` on $C_7$ (`1.445042 → 1.469396`, `gap = +0.1345`), `+0.0034` on $C_9$, `+0.0002` on $C_{11}$. All `C_7^{1..4}` 2D frontiers stay `100%` inside the triangle and below `M82-CEIL`. `C_5^2 I_5` compass exact (`err = 2.2e-16`).
3. **`Thm 84-2a` (Certified PF Through $C_7^{10}$ & Unconstrained $R_2$ Through $C_7^6$):**
   - `0` conflicts, `comp = 1`, `max_aff_err = 0.0e+00`, `max_gap = 9.8e-11`, `max_res = 7.9e-12` across all `11` sets.
   - `C_7^{10} I_{134705}` (`6.45M` pairs, `1.03s`): `max_R2 = 1.391121`, **`max_nu0 = 0.928809`** (global max across all 9 $C_7$ record IS: `0.929519` on `I_{367}`, **`0.0705` below `1`** and **`0.0492` below `T1`**!).
   - Unconstrained $\max R_2$ (`C_7^{1..6}`): plateaus at `1.469396` (`+0.134480` below `R_2^* = 1.603875`).
4. **`Thm 84-2b` ($C_7^8$, `5.76M` Lean Coupled Pareto, `alm_r=8, sub_it=18`):**
   - `δ = 0.010`: `phi0 = 0.49284, EB1M = 0.44798, dgap = +0.04486, phi1 = +0.05035, d_couple = +0.00548`.
   - `δ = 0.015`: `phi0 = 0.47770, EB1M = 0.47147, dgap = +0.00623, phi1 = +0.03774, d_couple = +0.03151`.
   - `δ = 0.020`: `phi0 = 0.46357, EB1M = 0.48856, dgap = -0.02499, phi1 = +0.00365, d_couple = +0.02864` (`eps_B0(I_{12143}) = 0.02370 > 0.020`). Primal bounds from lean budget, not yet converged to `C_7^7` product floor.

## Artifacts
- [`m84a_exact_qc_r2_r3_triangle_and_unconstrained_r2_ceiling.py`](m84a_exact_qc_r2_r3_triangle_and_unconstrained_r2_ceiling.py) → [`m84a_out.json`](m84a_out.json)
- [`m84b_1rescue_r2_r3_max_nu0_c7n10_and_c7n8_dcouple.py`](m84b_1rescue_r2_r3_max_nu0_c7n10_and_c7n8_dcouple.py) → [`m84b_out.json`](m84b_out.json)
- [`checks/verify_move84.py`](checks/verify_move84.py) (`PASS 5/5`)
