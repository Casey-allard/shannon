# `r2_p5_w08` — Lean 4 Refutation of `POD1C-FINITE-POSET-ANSATZ` via `Cbar_7 ⊔ K_1`

Standalone pure `Init`-only Lean 4.32.2 module:
[`../staging/RefutePod1c.lean`](../staging/RefutePod1c.lean).

## Proved (Lean 4.32.2, `Init`-only, zero `sorry` / `admit` / `native_decide`)
- **Exact rational arithmetic:** For `c = 30685/100000 = 6137/20000` and `q_lb = 3317667/1000000`:
  - `c * q_lb = 20360522379/20000000000` (`= 1.01802611895`),
  - `1018/1000 < c * q` and `1 < c * q` for every rational `q ≥ 3317667/1000000`,
  - sharply, `1 < c * q` for every rational `q > 20000/6137` (`= 1/c ≈ 3.258921297`).
- **Cubic minimal polynomial bracket for `ϑ(C_7)`:**
  - `p_vt(t) = t^3 + 7t^2 - 49t + 49` satisfies the exact `Int` identity `(7r)^3 + 7(7r)^2(2+r) - 49(7r)(2+r)^2 + 49(2+r)^3 = 392(r^3 - r^2 - 2r + 1)` linking `t = 7ρ/(2+ρ)` to `ρ = 2 cos(π/7)`.
  - `p_vt(3317667/1000000) < 0 < p_vt(3317668/1000000)` and `p_vt(20000/6137) < 0`.
  - Strict monotonicity on `[3, ∞)` via exact factorization around `t = 3`, proving every rational root `t ≥ 3` lies in `(3.317667, 3.317668)` and satisfies `1018/1000 < c * t`, `1 < c * t`.
- **Exact rational `7×7` `LDL^T` Schur-complement PSD certificate:**
  - With `e2 = 501211/625000`, `e3 = 3568959/10000000`, `1 + 2e2 + 2e3 = 3317667/1000000`, the matrix `S = M - (q_lb/7) J_7` factors exactly as `S = L D L^T` with 6 strictly positive rational pivots.
  - Proves unconditionally in-kernel that `b_th = (q_lb/7) · 1_7 ∈ TH(C_7)` and its zero-padded 8-vertex extension `b_ext ∈ TH(compl (Cbar_7 ⊔ K_1))` under the exact GLS theta-body SDP predicate.
- **Finite-graph certificates:**
  - Co-homomorphism inclusion `incl : Cbar_7 ≤ Cbar_7 ⊔ K_1` (`incl_isCohom`).
  - Independent sets `diag7` (size 7 in `C_7 ⊠ Cbar_7`), `diag8` (size 7 in `C_7 ⊠ (Cbar_7 ⊔ K_1)`), and `set10 = diag8 ∪ {(0,7), (2,7), (4,7)}` (size 10 in `C_7 ⊠ (Cbar_7 ⊔ K_1)`).
- **Refutation theorems:**
  - `refute_pod1c_via_Cbar7_disj_K1` (contravariance along `incl` + Kronecker closure on `C_7 ⊠ Cbar_7`),
  - `refute_pod1c_direct_product` (direct Kronecker closure on `C_7 ⊠ (Cbar_7 ⊔ K_1)` without contravariance),
  - `refute_pod1c_TH_default` (unconditional: assumes only `c · 1_7 ∈ C(C_7)` and `TH(compl (Cbar_7 ⊔ K_1)) ⊆ C(Cbar_7 ⊔ K_1)`),
  - `refute_pod1c_for_any_lb` and `refute_pod1c_for_any_minpoly_root`.

## Exact Arithmetic (Python 3.15)
- `script.py` independently cross-checks all rational identities, `LDL^T` reconstruction (exact error `0`), minimal polynomial signs, and graph relations; outputs saved to `output.json`.

## Scope / Honesty Note
- **What is refuted:** extending `POD1C-FINITE-POSET-ANSATZ` (`c = 0.30685`, `c · 1_7 ∈ C(C_7)`) globally while keeping `C(H) = TH(compl H)` on the 8-vertex disjoint union `H = Cbar_7 ⊔ K_1`.
- **What is NOT proved:** this theorem does not produce a new upper bound on `Θ(C_7)`, and does not by itself rule out a hypothetical global corner family that shrinks `C(H)` below `TH(compl H)` on every graph `H` with `Cbar_7 ≤ H`.
- **Not a candidate:** `is_candidate: false`, `gate_passed: false`.

## Artifacts
- `../staging/RefutePod1c.lean`
- `compile_and_verify.log`
- `script.py`, `output.json`
- `submission.json`, `README.md`
