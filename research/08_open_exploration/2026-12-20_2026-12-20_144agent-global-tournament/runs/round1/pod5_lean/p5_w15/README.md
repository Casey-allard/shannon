# `p5_w15` — Bucket 16: Fractional / Submodular Haemers Lock (`7/2`)

## Summary
Standalone pure Lean 4.32.2 formalization (zero external imports, `Init` only, zero `sorry`, zero `admit`, zero `native_decide`, zero errors, zero warnings) of the exact submodular Haemers rank lock on odd cycles `C_{2k+1}` (`k ≥ 2`).

Canonical module: [Bucket16HaemersSubmod.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/Bucket16HaemersSubmod.lean) (copy also in this directory).
Compiler & axiom log: [compile_axioms.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/p5_w15/compile_axioms.log).

## Closest Closed Bucket(s)
- **Bucket 16** (Fractional / Non-Commutative Haemers `H_f^F`), and **Bucket 2** (`GL`-Invariant / Rank / Haemers / CVZ).
- **Status:** Auto-rejected family (3) ("any field/submodular Haemers rank") **confirmed locked** at `7/2 = 3.5 > ϑ(C_7)`. Not a candidate upper bound (`is_candidate = false`, `gate_passed = false`).

## What Is Proved in Pure Lean 4.32.2 (`proved (Lean)`)
All theorems compile with exit code `0` and depend only on standard Lean 4 axioms (`propext`, `Classical.choice`, `Quot.sound`; `indep_eq` uses only `[propext, Quot.sound]`; `seven_halves_strictly_above_lovasz_upper` uses no axioms):

1. **Generic ordered additive commutative monoid axioms** (`SubmodHaemersAxioms`): `0 ≤ f(S) ≤ |S| • one`, monotonicity, submodularity `f(S ∪ T) + f(S ∩ T) ≤ f(S) + f(T)`, `f(∅) = 0`, and non-neighbor additivity `v ∉ N[S] → f(S ∪ {v}) = f(S) + one` (which holds verbatim for the row rank `f(S) = rk(M[S, V])` of every Haemers matrix over any field, division ring, or `II_1` von Neumann factor).
2. **Derived independent-set axiom** (`SubmodHaemersAxioms.indep_eq`, `SubmodHaemersRank.indep_eq`): `f(I) = |I| • one` for every independent set `I`.
3. **Universal odd-cycle rotational-averaging lock** (`SubmodHaemersAxioms.odd_cycle_lock_gen`, `odd_cycle_submod_haemers_lock`, `odd_cycle_submod_haemers_lock_unit`, `odd_cycle_submod_haemers_lock_Q`): for all `k ≥ 2`,
   - `f(e_i) + f(e_{i+1}) ≥ 3 • one` (submodularity + monotonicity + `f({i, i+2}) = 2`, `f({i+1}) = 1`),
   - `f(e_i) + (k - 1) • one ≤ f(V)` (adding the non-adjacent odd tail `{i+3, i+5, ..., i+2k-1}`),
   - summing over all `n = 2k + 1` cyclic rotations and doubling yields `2 • f(V) ≥ (2k + 1) • one`.
4. **Explicit odd-cycle corollaries** (in unscaled `Nat`, scaled `Nat` with arbitrary block size `d`, and self-contained quotient rationals `QRat`, clearing denominator by `2`):
   - `C_5`: `2 * f(V) ≥ 5` (`f(V) ≥ 5/2 = 2.5`)
   - `C_7`: `2 * f(V) ≥ 7` (`f(V) ≥ 7/2 = 3.5`)
   - `C_9`: `2 * f(V) ≥ 9` (`f(V) ≥ 9/2 = 4.5`)
5. **Exact rational comparison** (`seven_halves_strictly_above_lovasz_upper`): `7 * 500 > 2 * 1659`, i.e., `7/2 > 3.318`.
6. **Exact tightness** (`edgeIncidence_satisfies_axioms`, `c5_exact_tight`, `c7_exact_tight`, `c9_exact_tight`): for all `n ≥ 4`, the edge-incidence function `g(S) = |{e ∈ E(C_n) : e ∩ S ≠ ∅}|` satisfies all `SubmodHaemersRank n 2` axioms with `g(V) = n`, proving `H_f(C_5) = 5/2`, `H_f(C_7) = 7/2`, `H_f(C_9) = 9/2` are exact.
7. **Necessity of non-neighbor additivity** (`odd_cycle_indep_card_le`, `uniform_matroid_refutes_weak_axioms`): for all `k ≥ 1`, `α(C_{2k+1}) ≤ k`, and the uniform matroid `U_{k,2k+1}(S) = min(|S|, k)` satisfies `0 ≤ f(S) ≤ |S|`, monotonicity, submodularity, and `f(I) = |I|` for every independent set `I` of `C_{2k+1}`, yet `2 * f(V) = 2k < 2k + 1`. Thus the weaker 4-axiom set without `nonadj_add` is strictly insufficient to lock `f(V) ≥ (2k+1)/2`.

## What Is Only Numerical / External (Not Formalized Here)
- The decimal value `ϑ(C_7) = 3.3176672073940954 < 3.318` (from `MASTER_OBSTRUCTION_MAP_2026-12-20.md` / `ShannonC7/`).
- The `Cbar_7` LP check (`H_f(Cbar_7) ≥ 7/3`) was verified numerically with `scipy.optimize.linprog` (`2.333333`) during exploration, not formalized in Lean.
- The linear-algebraic realization of `edgeIncidence` as `rk(M[S, V])` for the `k = 2` Haemers matrix `M = BᵀB` over an arbitrary field is stated in comments, not formalized as matrix algebra in Lean.

## What Was Killed / Excluded
- The naive hypothesis that `{0 ≤ f(S) ≤ |S|, mono, submod, f(I) = |I| for indep sets}` alone implies `f(V) ≥ (2k+1)/2` on `C_{2k+1}` is **refuted in Lean** by the uniform matroid `U_{k, 2k+1}` (`f(V) = k < (2k+1)/2`).
- Any fractional/submodular Haemers rank approach to `Θ(C_7) < ϑ(C_7)` is **formally locked** at `≥ 7/2 = 3.5`.
