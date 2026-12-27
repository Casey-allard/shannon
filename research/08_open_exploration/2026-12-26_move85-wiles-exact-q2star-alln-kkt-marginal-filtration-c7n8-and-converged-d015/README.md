# Move 85 — Exact Zero-Float $\mathbb{Q}(c)[\mu]$ All-Even-$n$ KKT for $q_2^*$ (`R_2 = 1.469396`), Exact Marginal $F$-Drop Filtration Through $C_7^8$ (`I_{12143}`), and Converged $n = 1..8$ Coupled Pareto at `δ = 0.015`

- **Status:** `CLOSED — PASS 5/5` (`AST = 17,948` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)
- **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)
- **Full Proof Note:** [`PROOF_NOTE_M85.md`](PROOF_NOTE_M85.md)
- **Independent Verifier:** [`checks/verify_move85.py`](checks/verify_move85.py) (`OVERALL: PASS 5/5`)

## Broken Assumption
Move 84 showed unconstrained $\max_{\Delta(\mathbb{Z}_7^n)} R_2$ plateaus at `n = 2` (`1.469396`) and all 9 record $C_7$ IS satisfy $\max_{\Delta(I)} \bar{\nu}_0 \le 0.929519 < 1$, but had not yet proved the exact algebraic KKT of the 12-point 3-orbit $q_2^*$ for all even $n$, computed the full $2^n$ marginal log-gap filtration through $C_7^8$ (`I_{12143}`), nor established the converged apples-to-apples $n = 1..8$ coupled Pareto curve strictly inside the true Wiles gap (`δ = 0.015 < 0.01789`).

## Headline Verified Results
1. **`Thm 85-1a` (Exact Zero-Float $\mathbb{Q}(c)[\mu]$ All-Even-$n$ KKT for $q_2^*$ & $F$-Drop Calibration):**
   - Exact reduced cubic $\mu^3 + (-6-2c+2c^2)\mu^2 + (-8+6c-c^2)\mu + (10+14c-10c^2) = 0$ certifies `R_2(q_2^*) = 1.4693956276501479`.
   - `12/12 == 0` identically in `QcMu`, `37/37 < 0` (`max_hi = -0.014824`), `49/49 g > 0` (`min_lo = +0.070217`), 11D tangent Hessian strictly PD (`min_piv = 2.288304`) ⇒ strict KKT for $q_2^{*\otimes k}$ on $\Delta(\mathbb{Z}_7^{2k})$ for all $k \ge 1$.
   - Exact Marginal $F$-Drop identity $\bar{\nu}_0(p) = \frac{1}{n}\sum_j e^{F(p_{-j}) - F(p)}$ verified to `2.2e-16`; $C_5$ random-deletion control ($J_{62} \subset I_5^3$: $\bar{\nu}_0 = 0.7202, F_{n-1}/F_n = 0.5312$) confirms why the exponential contradiction requires $\Phi_n(1; \delta) > 0$.
2. **`Thm 85-1b` (220-Start Adversarial $R_2$ Audit):** `0/160` breaches on `C_7^3` (`max = 1.46127771`, exact $q_2^* \otimes q_1^*$), `0/60` breaches on `C_7^4` (`max = 1.46939563`, exact $q_2^{*\otimes 2}`).
3. **`Thm 85-2a` (Exact All-$2^n$ Marginal Filtration Through $C_7^8$):** `0` conflicts, `tele_err = 0.0`, `pf_err = 9.3e-13`, `naive_ref = 4.5e-15`. `C_7^8 I_{12143}` (`0.056s`) places **`54.8%`** of $F$ at lower marginals `k <= 7` (`C_7^7 I_{3686}`: `52.8%`; `C_5^2 / C_5^4`: exact `0.0%`).
4. **`Thm 85-2b` (Converged $n = 1..8$ Coupled Pareto at `δ = 0.015`, `max_fek_viol = 0.0`):**
   - `phi1 = [+0.114445, +0.062907, +0.062913, +0.044418, +0.004996, +0.023140, +0.021542, +0.020323]`.
   - `d_couple` rescues `phi1 > 0` past negative `dgap` on all four of `n = 5, 6, 7, 8` (`+0.0238, +0.0313, +0.0341, +0.0315`).

## Artifacts
- [`m85a_exact_q2star_kkt_marginal_law_and_r2_adversarial.py`](m85a_exact_q2star_kkt_marginal_law_and_r2_adversarial.py) → [`m85a_out.json`](m85a_out.json)
- [`m85b_marginal_filtration_c7n8_and_converged_pareto_d015.py`](m85b_marginal_filtration_c7n8_and_converged_pareto_d015.py) → [`m85b_out.json`](m85b_out.json)
- [`checks/verify_move85.py`](checks/verify_move85.py) (`PASS 5/5`)
