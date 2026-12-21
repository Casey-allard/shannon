# `r2_p5_w03` — Kernel-Verified `α(C₉⊠²) ≥ 18`, `φ(C₉)² ≥ 18`, and Kills of `P2-W15`

Standalone pure `Init`-only Lean 4.32.2 formalization at [AlphaC9Sq18.lean](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/AlphaC9Sq18.lean) (839 lines, zero Mathlib, zero `sorry`, zero `admit`, zero `native_decide`, zero warnings, exit code `0`).

## Verification

Command:
```bash
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/staging/AlphaC9Sq18.lean
```
Captured log: [lean_check.log](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod5_lean/r2_p5_w03/lean_check.log).  
All **27** audited theorems depend strictly on subsets of `{propext, Classical.choice, Quot.sound}` (no `sorryAx`, no `Lean.ofReduceBool`, no custom axioms).

---

## Proved (`proved (Lean)`)

1. **Explicit 18-vertex independent set in `C₉⊠²`** (`decide`, zero conflicts over all 324 ordered pairs):
   ```
   [(0,0), (0,2), (1,5), (1,7), (2,1), (2,3), (3,6), (3,8), (4,2),
    (4,4), (5,0), (5,7), (6,3), (6,5), (7,1), (7,8), (8,4), (8,6)]
   ```
   - `witnessC9Sq18_length`: exact size `18`.
   - `witnessC9Sq18_nodup`: all 18 vertices distinct.
   - `witnessC9Sq18_no_conflict` / `witnessC9Sq18_indep`: `ListIndepSet C9Sq witnessC9Sq18`.
   - `witnessC9Sq18_conflictCount_zero`: `conflictCount C9Sq witnessC9Sq18 = 0`.
   - `witnessC9Sq18_d9_separation`: every distinct pair has modular `ℤ₉`-distance `≥ 2` in at least one coordinate (`C9_eq_or_adj_iff_d9_le_one` proves equivalence with `C9Sq.adj`).
   - `witnessC9Sq18_eq_coset_set`: equals the 2-coset union `⟨(2,1)⟩ ∪ (⟨(2,1)⟩ + (0,2))` (`{(2k mod 9, (k + 2j) mod 9) : k ∈ Fin 9, j ∈ {0,1}}`).
   - `witnessC9Sq18_maximal` & `witnessC9Sq18_dominating`: maximal (`0` addable vertices, `0` uncovered vertices in `ℤ₉²`).
   - `alpha_C9_ge_4` (`[0, 2, 4, 6]` in `C₉`) and `eighteen_gt_four_sq` (`4² = 16 < 18`).

2. **Cleared-denominator `φ(C₉)² ≥ 18` and `√18` brackets:**
   - `eighteen_le_phi_C9_sq`: validity (`18 ≤ φ(C₉⊠²)`) + submultiplicativity (`φ(C₉⊠²) ≤ φ(C₉)²`) implies `Q.ofNat 18 ≤ Q.sq φ(C₉)`.
   - `vrana_eighteen_mul_c_sq_le_one` & `eighteen_le_inv_radius_sq`: Vrana Axiom 1 uniform-radius form (`InStabPolar C9Sq (fun _ => c²) → 18 ≤ (1/c)²`).
   - `sqrt18_bracket_5dp`: `(424264/10⁵)² < 18 < (424265/10⁵)²`.
   - `sqrt18_bracket_9dp`: `(4242640687/10⁹)² < 18 < (4242640688/10⁹)²`.
   - `phi_C9_gt_four` and `phi_C9_gt_4242640687`.

---

## Killed (`proved (Lean)` exact rational refutations)

- **`P2-W15-CHIBARF-RATIO-T016`** (`φ(C₉) = (9/2)·2^(-4/25)`, reported `4.027612819175876`, square `16.221665021189846 < 18`):
  - `kills_P2_W15_CHIBARF_RATIO_T016_exact_decimal`: unconditional kernel proof `(4027612819175876/10¹⁵)² < 18`.
  - `kills_P2_W15_CHIBARF_RATIO_T016`: for all `φ ≤ 4027613/10⁶` (cleared-denominator deficit `18·10¹² - 4027613² = 1778333522231`).
  - `t016_exact_formula_core` & `kills_P2_W15_CHIBARF_RATIO_T016_closed_form`: exact algebraic kill via `9²⁵ < 2⁸³` (`717897987691852588770249 < 9671406556917033397649408`).

- **`P2-W15-THETA-RATIO-T004`** (`φ(C₉) = ϑ(C₉)·2^(-1/25)`, reported `4.2408627025426044`, square `17.984916461816962 < 18`):
  - `kills_P2_W15_THETA_RATIO_T004_exact_decimal`: unconditional kernel proof `(42408627025426044/10¹⁶)² < 18`.
  - `kills_P2_W15_THETA_RATIO_T004`: for all `φ ≤ 4240863/10⁶` (cleared-denominator deficit `18·10¹² - 4240863² = 15081015231`).
  - `cos_pi_9_lt_9397_10000`, `lovasz_C9_lt_84573_19397`, `t004_exact_formula_core`, & `kills_P2_W15_THETA_RATIO_T004_closed_form`: given the real triple-angle cubic `8x³ = 6x + 1` (`x = cos(π/9) ≥ 1/2`), pure cubic monotonicity yields `x < 9397/10000`, hence `ϑ(C₉) = 9x/(1+x) < 84573/19397`, and exact `pow50Nat`/`pow25Nat` reduction verifies `84573⁵⁰ < 4 · 18²⁵ · 19397⁵⁰`.

---

## Exact / Numerical Reference Only (not formalized in Lean)

- Float64 reference values (computed via Python 3.15): `sqrt(18) = 4.2426406871192848`, `vartheta(C_9) = 9 cos(pi/9)/(1 + cos(pi/9)) = 4.3600895814340648`, linear deficits `0.215027867943409` (`T016`) and `0.00177798457668` (`T004`).
- In `Init`-only Lean 4.32.2 (without `Real.cos`), the closed-form theorem for `T004` takes the triple-angle identity `8x³ = 6x + 1`, `x ≥ 1/2`, and `ϑ(C₉) = 9x/(1+x)` as explicit hypotheses; the reported-decimal and 6dp rational refutations are completely unconditional.
