# Move 87 — Exact Zero-Float $\mathbb{Q}(c)$ Proof of the 13-Point Sheared Lovász Wave $\Psi_{2,1}(C_7) = 7 + \vartheta_7$ and Proportional-Rank `Track M` (`Conj T2-M3`, Seam `S6`) Through $C_7^8$ (`5.76M`)

- **Status:** `CLOSED — PASS 5/5` (`AST = 12,397` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)
- **Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)
- **Full Proof Note:** [`PROOF_NOTE_M87.md`](PROOF_NOTE_M87.md)
- **Independent Verifier:** [`checks/verify_move87.py`](checks/verify_move87.py) (`OVERALL: PASS 5/5`)

## Broken Assumption
Move 42 (`M42-B`) only tested **fixed-$k$** `Track M` (`k = 5`, `d = 6, 7, 8`), and Socratic Step 22 recorded the anchor $\Psi_{2,1}(C_7) = 7 + \vartheta_7$ without proving its exact zero-float 13-point KKT or testing **proportional-rank $\theta = 1/2$** (`Conj T2-M3`: `(2,1), (4,2), (6,3), (8,4)` up to `5.76M` states).

## Headline Verified Results
1. **`Thm 87-1a` (Exact Zero-Float $\mathbb{Q}(c)$ KKT for the 13-Point Sheared Lovász Wave):**
   - $\Psi_{2,1}(C_7) = 7 + \vartheta_7 = 6 + 6c - 2c^2 = 10.317667207394095$, $v^* = \frac{1 + 2c - c^2}{14} = 0.096921133420872$.
   - `13/13 == 0` identically in $\mathbb{Q}(c)$, `2` off-support zero sites (`(1, 3), (2, 4)`), `34` strictly positive (`min_lo = +0.005327`), exact $\rho_{\mathrm{cancel}}(2, 1) = 0.233495$.
   - `C_5` exact compass: $\Psi_{2,1}(C_5) = 5.0$ ($\rho_{\mathrm{cancel}} = 0.254644$), $\Psi_{4,2}(C_5) = 25.0$ (`err = 4.4e-16`).
2. **`Thm 87-1b` & `Thm 87-2a` (`Conj T2-M3`, Seam `S6` — `chord_viol = 5.0e-14`, `supermult_viol = 1.9e-14`):**
   - **`s = 1.0, θ = 1/2` (`(2,1), (4,2), (6,3), (8,4)`):** **`R = [1.03177 → 1.01337 → 1.00253 → 1.00000]`**, `rate = [3.21211 → 3.24981 → 3.26913 → 3.28016]`. On `(8, 4)` (`5.76M`), raw chord $U^{\otimes 3} \otimes U_{I_{367}}$ (`13401.8430`) wins outright!
   - **`s = 1/φ = 0.618034, θ = 1/2`:** **`R = [1.08298 → 1.06691 → 1.04485 → 1.02917]`**, `rate` flat at `3.291975` (`-0.0257` below $\vartheta_7$).
   - **`Conj T2-M3` PASSES STRONGLY** — proportional-rank `Track M` stays alive as a primary Wiles contradiction target!

## Artifacts
- [`m87a_exact_qc_13pt_sheared_wave_and_d1_4_triangle.py`](m87a_exact_qc_13pt_sheared_wave_and_d1_4_triangle.py) → [`m87a_out.json`](m87a_out.json)
- [`m87b_trackm_proportional_rank_c7n2_8.py`](m87b_trackm_proportional_rank_c7n2_8.py) → [`m87b_out.json`](m87b_out.json)
- [`checks/verify_move87.py`](checks/verify_move87.py) (`PASS 5/5`)
