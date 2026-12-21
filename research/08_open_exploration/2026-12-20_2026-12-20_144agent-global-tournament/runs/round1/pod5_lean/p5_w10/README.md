# `p5_w10` — Uniform `Φ_d(ρ) < 1` Implies `Θ(G) ≤ ρ` (Pure Lean 4.32.2)

**Status:** `proved (Lean)` (conditional reduction theorem; **not** a candidate bound on `Θ(C₇)` itself).

## Files
- [UniformPhiImpliesTheta.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w10/UniformPhiImpliesTheta.lean) (1,613 lines; identical copy in `runs/round1/pod5_lean/staging/UniformPhiImpliesTheta.lean`)
- [compile_axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w10/compile_axioms.log)
- [submission.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w10/submission.json)

## What Is Proved in Pure Lean 4.32.2 (`Init` only)
Zero external imports, zero `sorry`, zero `admit`, zero `native_decide`, zero compiler warnings. Every audited theorem depends only on a subset of `[propext, Classical.choice, Quot.sound]`.

All ratios are formalized in exact `Nat`/`Int` arithmetic with cleared denominators:
1. **Power & threshold arithmetic:**
   - `uniform_gap_threshold`: for `ρ = p/q > 1` and `c = cN/cD < 1`, once `d ≥ cN * q + 1`, `cN * (p^d + q^d) < cD * p^d` (so `c < ρ^d / (ρ^d + 1) ≤ ρ^d / ⌈ρ^d⌉`).
   - `hasIndepSize_pow`: constructive supermultiplicativity `HasIndepSize G d M → HasIndepSize G (k * d) (M ^ k)` using `List.Nodup` and `tupleAppend`.
   - `eventual_strict_implies_all_d_strict`: if `M * q^d < p^d` for all `d ≥ d₀`, then `M * q^d < p^d` for **every** `d > 0` (exact `k`-th root cancellation in `Nat`).
2. **Exact optimal-face polytopes `P_d(ρ)` (exact slice `∑ x = ρ^d`) and `P_d^≥(ρ)` (super-level slice `∑ x ≥ ρ^d`):**
   - `lovasz_slack_iff_on_slice`: on `∑ x = ρ^d`, the DC terms cancel identically, so the cleared-denominator Lovász complementary-slackness constraint holds iff `x^T A^{⊗d} x ≤ ρ^d` (for **any** `θ > 0`, no irrational approximation required).
   - `indep_eq_in_Pd` & `exact_slice_phi_lt_one_refutes_eq`: an independent set `I` of exact size `M = ρ^d` embeds as unscaled `1_I ∈ P_d(ρ)` with `Φ_d(1_I) = 1`; hence `Φ_d(ρ) < 1` refutes `M = ρ^d`.
   - `indep_ge_in_PdGe` & `range_polytope_phi_lt_one_forces_lt`: any independent set `I` of size `M ≥ ρ^d` embeds as unscaled `1_I ∈ P_d^≥(ρ)` with `Φ_d(1_I) = 1`; hence `Φ_d^≥(ρ) < 1` forces `M < ρ^d` directly.
   - `indep_ge_fixed_rhs_lovasz_slack`: when `2 ρ^d ≥ θ^d` (verified for `ρ = 33/10`, `θ_hi = 33176672073940955/10^16` at `d = 1, 2`), unscaled `1_I` of size `M ≥ ρ^d` also satisfies the fixed-RHS Lovász constraint `M(1 - M/θ^d) ≤ ρ^d(1 - ρ^d/θ^d)`.
   - `indep_ge_scaled_subset_in_Pd` & `exact_slice_phi_lt_ceil_ratio_forces_lt`: for **any** `I` of size `M ≥ ρ^d`, taking a prefix subset `I' ⊆ I` of size `M' = ⌈ρ^d⌉` gives scaled `x = (ρ^d / M') · 1_{I'} ∈ P_d(ρ)` (exact slice!) with `Φ_d(x) = ρ^d / M' ≥ ρ^d / (ρ^d + 1)`. Hence `Φ_d(ρ) < ρ^d / ⌈ρ^d⌉` forces `M < ρ^d`.
   - `uniform_exact_slice_phi_implies_theta_le`: uniform `Φ_d(ρ) ≤ cN/cD < 1` for all `d ≥ d₀` (with `ρ = p/q > 1`) implies `α(G^⊠ᵈ) < ρ^d` for **every** `d ≥ 1` and `Θ(G) ≤ ρ`.
   - `uniform_range_phi_implies_theta_le`: uniform `Φ_d^≥(ρ) < 1` for all `d ≥ 1` implies `α(G^⊠ᵈ) < ρ^d` for **every** `d ≥ 1` and `Θ(G) ≤ ρ`.
3. **Concrete `C₇^⊠ᵈ` instantiation & finite witnesses (zero `native_decide`):**
   - `cubeList_isClique`, `c7_indep_cube_sum_le_one`, `c7_indep_psi_sumSq` (`∑ y_v² = 2ᵈ |I|`, i.e., `Ψ_d(1_I) = Φ_d(1_I) = 1`).
   - `c7_uniform_phi_implies_theta_le`, `c7_uniform_range_phi_implies_theta_le`.
   - `witnessC7_d1` (`{0, 2, 4}`, size `3`, `Φ_1 = 1`), `witnessC7_d2` (10-set, `Φ_2 = 1`, `∑ y_v² = 40`, `10 * 10² < 33²`).
   - Threshold checks: `9 * (33² + 10²) = 10701 < 10890 = 10 * 33²` (`d = 2`); `99 * (33⁴ + 10⁴) < 100 * 33⁴` (`d = 4`).

## Subtle Mathematical Distinction Documented
A single exact-slice bound `Φ_d(ρ) < 1` (with `∑ x = ρ^d`) **by itself** only refutes `M = ρ^d` (indeed, if `ρ^d ∉ ℤ`, `Φ_d(ρ) < 1` holds trivially on `[0,1]^N ∩ {∑ x = ρ^d}`). To rule out **all** `M ≥ ρ^d`, one needs either:
1. A bound `Φ_d(ρ) < ρ^d / ⌈ρ^d⌉` (in particular, any **uniform** `c < 1` with `Φ_d(ρ) ≤ c` for all `d ≥ d₀`, via `uniform_exact_slice_phi_implies_theta_le`), **or**
2. A bound `Φ_d^≥(ρ) < 1` on the super-level polytope `P_d^≥(ρ)` (`∑ x ≥ ρ^d`, via `uniform_range_phi_implies_theta_le`).

## What Is NOT Claimed
- No proof that `Φ_d(ρ) ≤ c < 1` uniformly for `C₇` at any `ρ < ϑ(C₇)`.
- No improvement to the certified `Θ(C₇)` corridor (`[3.258840066218353, 3.3176672073940954]`).
- No Species 1/2 candidate manifest (this is a formal reduction theorem, so `is_candidate: false`, `gate_passed: false`).

## Closest Exclusion Buckets
Buckets **20, 21, 25, 26, 27** obstruct specific relaxation families for proving the hypothesis `Φ_d(ρ) < 1`. This Lean module formalizes the reduction itself and makes no assumption on how a future proof establishes `Φ_d(ρ) < 1`.

## Verification Command
```bash
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/UniformPhiImpliesTheta.lean
```
