# r2_p5_w04 — Kernel-Verified `α(C₁₃^{⊠ 2}) ≥ 39` and Kill of `P2-W15-THETA-REFLECT-T097`

Standalone pure Lean 4.32.2 formalization (`Init`-only, zero external imports, zero `sorry`, zero `axiom`, zero `native_decide`, zero `partial`, exit code `0`, zero warnings, standard axioms `[propext, Classical.choice, Quot.sound]` only).

- Primary staging module: [AlphaC13Sq39.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/AlphaC13Sq39.lean)
- Identical local copy: [AlphaC13Sq39.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w04/AlphaC13Sq39.lean)
- Compile & `#print axioms` log: [compile_axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w04/compile_axioms.log)
- Certificate generator / independent check: [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w04/script.py) → [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w04/output.json)

## Proved (Lean 4.32.2)

1. **Explicit 39-vertex independent set in `C₁₃ ⊠ C₁₃`** (3 cosets of `⟨(1,2)⟩` in `ℤ₁₃ × ℤ₁₃` shifted by `(0,0),(0,4),(0,8)`):
   `S = { (r, (2r + 4j) mod 13) : r ∈ Fin 13, j ∈ Fin 3 }`.
   - `c13SqWitness39Coords_length`: length `39` (`decide`, axioms: `[propext]`).
   - `c13SqWitness39Coords_nodup`: pairwise distinct (`decide`, axioms: `[propext]`).
   - `c13SqWitness39_indep`: zero conflicts across all `39 × 39 = 1,521` pairs (`decide` + bijection lift to `Fin (13 * 13)`).
   - `c13SqWitness39_card`: exact cardinality `39` (`decide` via Fubini `sumNat_mul`).
   - `c13SqWitness39_maximal`: maximal in `C₁₃ ⊠ C₁₃` (`0` uncovered vertices).
   - `c13Sq_alpha_ge_39`: `∃ S, isIndepSet c13Sq S = true ∧ cardBool S = 39`.
2. **Exact single-copy bound `α(C₁₃) = 6`**:
   - `c13Witness6_indep` & `c13Witness6_card`: explicit `{0, 2, 4, 6, 8, 10}` independent set of size `6`.
   - `c13_alpha_le_six`: double-counting proof `2 * cardBool S ≤ 13 ⇒ cardBool S ≤ 6` (axioms: `[propext, Quot.sound]`).
3. **Submultiplicative lower bound `φ(C₁₃)² ≥ 39`**:
   - `phi_c13_sq_ge_39`: `Qnn.ofNat 39 ≤ φ.val c13Graph * φ.val c13Graph` for every `ValidSubmultPhi`.
   - `phi_c13_sq_ge_39_nat`: `39 * (φ.val c13Graph).den ^ 2 ≤ (φ.val c13Graph).num ^ 2`.
4. **Exact dual PSD certificate `ϑ(C₁₃) ≤ 129/20 = 6.45` (no `Real.cos`, no Mathlib)**:
   - `M20 = 129 I - 20 J + 66 A_{C₁₃}` (clearing denominator `20` of `M = (129/20) I - J + (33/10) A_{C₁₃}`).
   - `10000 * M20 = B_certᵀ B_cert + R_cert`, with `max|B_cert| = 1040`, `max|R_cert| = 9097`, symmetric `R_cert`, and strict diagonal dominance (`min_i (R_ii - ∑_{j≠i} |R_ij|) = 4036 > 0`), all verified by `decide`.
   - `M20_psd` / `M20_pd`: `∀ x : Fin 13 → Int, 0 ≤ quadForm M20 x` (and strictly `> 0` for `x ≠ 0`).
   - `c13_lovasz_dual_bound`: for every finite rank-`r` weighted PSD matrix `X = ∑ w_m u_m u_mᵀ` (`w_m ≥ 0`, `X_{ij} = 0` on edges of `C₁₃`), `20 * ∑_{i,j} X_{ij} ≤ 129 * Tr(X)`.
5. **Exact arithmetic inequality**:
   - `t097_pow100_lt_39_pow50`: `13 ^ 3 * 129 ^ 94 < 39 ^ 50 * 20 ^ 94` (`decide`, **no axioms**).

## Killed (Lean 4.32.2)

- **`P2-W15-THETA-REFLECT-T097`** (`φ(G) = max(α(G), ϑ(G)^0.97 · ϑ(Ḡ)^0.03)`):
  - `kill_P2_W15_THETA_REFLECT_T097` proves `False` from `ValidSubmultPhi`, `t ≤ 129/20`, `t * tbar = 13`, and `φ(C₁₃) ≤ α(C₁₃) ∨ φ(C₁₃)^100 ≤ t^97 * tbar^3`.
  - Float reference (from `script.py`): `ϑ(C₁₃) ≈ 6.404168562937`, `ϑ(C̄₁₃) ≈ 2.029927830950`, `φ_T097(C₁₃) ≈ 6.187187676170 < √39 ≈ 6.244997998398` (`gap = 0.057810322229`; squared `38.281291340145 < 39`, `gap = 0.718708659855`).

## Numerical / Reference Only

- Float64 values in `output.json` (`theta_C13`, `phi_T097_C13`, eigenvalue check `min_eig_M20`) are diagnostic cross-checks only; every theorem above uses pure exact `Nat`/`Int`/`Qnn` arithmetic in Lean 4.32.2.

## Verification

```sh
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/AlphaC13Sq39.lean
```
