# Move 86 — Analytic No-Go Sealing Fixed-$\delta$ $\Phi_n(1; \delta)$, Pivot to Supercritical $G_n(s; \delta)$ Across $C_7^{1..8}$, and $C_7^5$ Forensics

- **Status:** `CLOSED — PASS 5/5` (`AST = 10,313` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)
- **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)
- **Full Proof Note:** [`PROOF_NOTE_M86.md`](PROOF_NOTE_M86.md)
- **Independent Verifier:** [`checks/verify_move86.py`](checks/verify_move86.py) (`OVERALL: PASS 5/5`)

## Broken Assumption
Moves 81–85 tracked fixed-$\delta$ $\Phi_n(1; \delta) = \min_{\epsilon_{B_0}(p) \le \delta} \bar{\mu}(p; u_1)$ hoping $\liminf \Phi_n(1; \delta) > 0$. Here we prove analytically that both fixed-$\delta$ $\Phi_n(1; \delta)$ (`<= c_0 e^{-n delta}`) and box-constrained $\Psi_n(\delta)$ (`<= c_0 e^{-n delta}/(1+e^{-n delta})`) collapse exponentially to `0` for every $\delta > 0$, and pivot to the **mixture-immune, random-set-immune, Motzkin-Straus-exact** supercritical log-supersaturation $G_n(s; \delta)$.

## Headline Verified Results
1. **`Thm 86-1a` (Exact Analytic No-Go Sealing Fixed-$\delta$ $\Phi_n(1; \delta)$):**
   - Exact mixture formula verified to `8.6e-16`; at `δ = 0.015, n = 200`: `mix(I_367) = 0.01269`, `box_rand_set = 0.02495` (`C_7^3 M=35` witness `0.2069 <= 0.2678`).
2. **`Thm 86-1b` (Supercritical $G_n(s; \delta)$ Theory & Exact Motzkin-Straus Tightness):**
   - `s_rand(0.015) = 0.570902`; random sets yield $\max(0, r(s) - \delta) > 0$ for all $s > s_{\mathrm{rand}}$.
   - Exact Motzkin-Straus $G_n(1; \delta) \ge \epsilon_n - \delta$ achieved with **`excess = +0.000000`** on `C_7^1` (`0.100650 / 0.085650`) and `C_7^2` (`0.047969 / 0.032969`); `C_5^2` compass exact (`0.0e+00`).
3. **`Thm 86-2a` ($G_n(s; \delta)$ Scaling Across $C_7^{1..8}$, `80.285s`):**
   - `9` `(s, δ)` pairs, `l2_viol = 0.0`, `fek_viol = 2.2e-14`, `min_ms_ex = +6.50e-11`.
   - At `δ = 0.015`: `G_5(1/φ) = 0.00147, G_5(0.75) = 0.00224, G_5(1.0) = 0.00419` (just `+0.00100` above `ε(I_{367}) - 0.015`); `C_7^8`: `G_8(1/φ) = 0.00587, G_8(1.0) = 0.01629` (1-step OpenMP shrinkage upper bounds on `n >= 6`).
4. **`Thm 86-2b` (`C_7^5` `phi1 = +0.00500` Forensics):** `supp = 389`, **`mass_I367 = 0.9743`**, `maxp/Z = 1.009`, `l2/cap = 0.990` (NOT a mixture cheat), `G_5(1.0) = +0.01051`.

## Artifacts
- [`m86a_phi1_nogo_and_supercritical_gn_theory.py`](m86a_phi1_nogo_and_supercritical_gn_theory.py) → [`m86a_out.json`](m86a_out.json)
- [`m86b_supercritical_gn_c7n1_8_and_c7n5_anatomy.py`](m86b_supercritical_gn_c7n1_8_and_c7n5_anatomy.py) → [`m86b_out.json`](m86b_out.json)
- [`checks/verify_move86.py`](checks/verify_move86.py) (`PASS 5/5`)
