# p5_w03 — Vrana Axiom 1: Anti-Blocking Corner Validity Implies `α(G) ≤ φ(G)`

**Status:** `proved (Lean)` (infrastructure module — `is_candidate: false`, `gate_passed: false`)  
**Lean version:** Lean 4.32.2 (`/opt/homebrew/bin/lean`, `Init` only — zero Mathlib, zero external imports, zero `sorry`, zero `native_decide`, zero custom axioms)  
**Primary staged module:** [`../staging/VranaValidity.lean`](../staging/VranaValidity.lean)  
**Self-contained copy:** [`VranaValidity.lean`](VranaValidity.lean) (SHA-256 `dd38577dc9d2480b1319bbd96f810d1341b1b1cd65aab24c0909f71c8a1b0d75`, 1,203 lines, 120 theorems)  
**Compile & axiom log:** [`lean_check.log`](lean_check.log)

## What Is Proved (Pure Lean 4.32.2 Kernel)

1. **Exact Nonnegative Rationals (`Q`):** `num : Nat`, `den : Nat`, `0 < den`, with decidable cross-multiplication equivalence (`≈`), `≤`, `<`, `Pos`, `+`, `*`, `inv` (for `Pos`), and finite list sums `weightSum`.
2. **Graphs & Independent Sets:** `SimpleGraph`, `compl`, `strongProd`, `Kbar m`, `K m`, `cycleGraph n` (`C5`, `C7`, `C7bar`), duplicate-free `ListIndepSet G I`, self-contained pigeonhole bound `nodup_length_le_fin`, `α(K̄_m) = m`, and the diagonal independent set `{(v, v)}` of size `n` in `G ⊠ Gᶜ`.
3. **Anti-Blocking Polar `STAB(G)°`:** `InStabPolar G b` (`∀ I, ListIndepSet G I → ∑_{v ∈ I} b_v ≤ 1`), downward closure (`inStabPolar_downward`), coordinate bound `b_v ≤ 1`, rational convexity (`inStabPolar_convex`), and exact uniform characterization `InStabPolar G (fun _ => c) ↔ ∀ I indep, c * |I| ≤ 1`.
4. **Core Vrana Axiom 1 Theorems (`α(G) ≤ φ(G)`):**
   - `validity_uniform_mul_le_one`: `InStabPolar G (fun _ => c) → c * |I| ≤ 1`
   - `validity_uniform_card_le_inv`: `c > 0 → InStabPolar G (fun _ => c) → |I| ≤ 1 / c`
   - `validity_lower_bound_card_le_inv`: pointwise `(∀ v ∈ I, c ≤ b v) → c > 0 → InStabPolar G b → |I| ≤ 1 / c`
   - `vrana_axiom1_alpha_le_phi` & `vrana_axiom1_witness_le_phi`: any Vrana-valid corner family `C` forces `α(G) ≤ 1/c ≤ φ(G)`
   - `validity_complement_duality`: if `c_G * c_{Gᶜ}` is valid on `G ⊠ Gᶜ` on `Fin n`, then `n ≤ (1/c_G) * (1/c_{Gᶜ})`
5. **Exact Rational Proof Checks:**
   - **Parametric `K̄_m`:** `kbar_valid_iff`, `kbar_uniform_radius_le` (`c ≤ 1/m`), Gate 1 anchor `kbar_phi_ge_m` (`1/c ≥ m`), optimal admissibility `kbar_optimal_valid` (`1/m` valid), tightness `kbar_optimal_inv_eq` (`inv(1/m) = m`), submultiplicativity `kbar_optimal_submult`, and falsifier `kbar_refutes_over_radius` (`c > 1/m → ¬ InStabPolar`).
   - **Concrete `K̄_m` (`m = 1, 2, 3, 4, 5, 7`):** valid optimal radii `1/m`, Gate 1 bounds for `m = 2, 3, 4`, over-radius refutations (`51/100` on `K̄_2`, `34/100` on `K̄_3`, `26/100` on `K̄_4`), non-uniform refutation `(1/2, 1/3, 1/5)` on `K̄_3` (`31/30 > 1`), and product checks `K̄_2 × K̄_2 = K̄_4` and `K̄_2 × K̄_3 = K̄_6`.
   - **Concrete `C_5`, `C_7`, `C̄_7`:** `c5_valid_radius_le_half` (`c ≤ 1/2`), `alpha_c7_le_three` + `c7Indep_valid` (`α(C_7) = 3`), `c7_optimal_valid_1_3`, `c7_lov_hi_valid` (`301417/1000000`), `c7_refute_34_100`, `c7bar_valid_radius_le_half` (`c ≤ 1/2`), and exact Gate 3 rational complement squeeze (`φ(C_7) ≤ 3317667/1000000 ∧ φ(C_7)φ(C̄_7) ≥ 7 → φ(C̄_7) > 2109916/1000000`).

## What Is Numerical / Not Proved / Killed

- **Not proved:** This module does **not** construct a new anti-blocking corner body `C(G)` satisfying Vrana Axioms 1–5 with `φ(C_7) < ϑ(C_7) = 3.3176672073940954`, and makes no claim on `Θ(C_7)`.
- **No numerical approximations used:** Every theorem is kernel-checked exact rational/combinatorial arithmetic (`propext`, `Quot.sound`, and `Classical.choice` only where Lean's `by_cases`/`omega` uses it; zero `sorryAx`, zero `Lean.ofReduceBool`).
- **Refuted witnesses checked in Lean:** Over-radius assignments `51/100` (`K̄_2`, `C_5`), `34/100` (`K̄_3`, `C_7`), `26/100` (`K̄_4`), and non-uniform `(1/2, 1/3, 1/5)` (`K̄_3`).

## Closest Obstruction Buckets

Closest buckets in `MASTER_OBSTRUCTION_MAP_2026-12-20.md`: **Buckets 1, 3, 10, 13** (nonnegative packing, Hilbert-space orthogonal representations, non-self-dual cones, and Vrana corner axioms). Not killed because this is formal proof infrastructure for Axiom 1 rather than a candidate bound claiming to beat `ϑ(C_7)`.

## Re-verify

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/bin/lean \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/VranaValidity.lean
```
