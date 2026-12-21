# `r2_p5_w21` — Gate v8 Species 1 `C_5`-Null & Integer-`M` Verifier (Lean 4.32.2)

- **Role:** Gate v8 Species 1 formal verifier (`pod5_lean`)
- **Primary artifact:** [Species1V8Verifier.lean](../staging/Species1V8Verifier.lean)
- **Compile & axiom log:** [lean_check.log](lean_check.log)
- **Status:** `proved (Lean)` (`is_candidate: false`, `gate_passed: false` — formal verification infrastructure, not a $\Theta(C_7)$ upper-bound candidate)

## Proved (Lean 4.32.2, `Init`-only, zero `sorry` / `admit` / `native_decide`)

1. **Exact rational kernel (`Q`)**: cross-multiplication `equiv`, `le`, `lt`, `add`, `sub`, `mul`, `neg`, `pow`, Boolean checkers (`eqBool`, `leBool`, `ltBool`) with proved `iff` soundness/completeness and order lemmas.
2. **Gate v8 local-decay thresholds (`strictMargin = 1/10^9`)**: exact reduced-fraction equivalences for `localDecayBase d = (3/7)^d` (`81/2401`, `243/16807`, `729/117649`, `2187/823543` for `d=4..7`) and `requiredThreshold d = (3/7)^d * (1 + 10^-9)` (`34714285749/2401000000000`, `104142857247/16807000000000`, `312428571741/117649000000000` for `d=5..7`).
3. **`vartheta(C_7)^d` rational brackets & integer-`M` validity**:
   - Minimal polynomial `p(x) = x^3 - x^2 - 2x + 1` satisfies `p(373/207) = -197/8869743 < 0 < 181/1030301 = p(182/101)` and `p'(x) > 0` for all `x ≥ 373/207` (`cubicPDeriv_pos_of_ge_rhoLo`).
   - `f(r) = 7r/(2+r)` is strictly increasing for `r > 0` (`vartheta_strict_mono_rat`), mapping the bracket to `vtLo = 2611/787` and `vtHi = 637/192`.
   - Kernel-checked floor brackets `floor_d < vtLo^d < vtHi^d < floor_d + 1` for all `d = 1..7` yielding `[3, 11, 36, 121, 401, 1333, 4424]`, plus `no_int_in_vartheta_bracket` proving no integer `M` lies inside `[vtLo^d, vtHi^d]` for `d = 1..7`.
4. **Gate v8 Species 1 verifier (`verifySpecies1V8`, `verifySpecies1V8Strict`)**:
   - Soundness & completeness (`verifySpecies1V8_iff`, `verifySpecies1V8Strict_iff`), separation/implication (`verifySpecies1V8_implies_gateV8Only`), tolerance monotonicity (`verifySpecies1V8_monotone_tol`), `d=4` advisory independence (`verifySpecies1V8_advisory_d4_independent`), and individual rejection theorems for every failure mode (wrong direction, `d=5,6,7` at or below threshold, `C_5` control above `tol` at `d=4..7`, `isCertifiedAllCoords = false`, `assumesIrrationalIntegerSize = true`, invalid `intM.d7`).
5. **`decide` test suite**: **5 passing** and **20 failing** kernel-checked tests (all zero-axiom where audited), including exact boundary equality checks on `requiredThreshold d` (`d=5,6,7`), `C_5 @ sqrt(5)` tolerance boundaries (`1e-9` passes, `1e-9 + 1e-15` fails), flag/direction rejections, integer-`M` rejections (`0`, `122`, `402`, `1334`, `4425`), and explicit separation where `intM.d7 = 4425` fails `verifySpecies1V8Strict` while passing `verifyGateV8Only`.

## Exact

- Python 3.15 exact `Fraction` cross-check confirmed `p(373/207) = -197/8869743`, `p(182/101) = 181/1030301`, `vtLo = 2611/787`, `vtHi = 637/192`, all `d=1..7` floor brackets, and all Gate v8 `(3/7)^d * (1 + 10^-9)` thresholds matching `checks/verify_candidate.py::_checks_species1`.

## Numerical / Killed

- **None** (no numerical SDP/optimizer claims and no refuted conjecture in this task).

## Axiom Audit

From [lean_check.log](lean_check.log) (exit code `0`, `0` warnings):
- `verifySpecies1V8_iff`, `verifySpecies1V8Strict_iff`: `[propext]`
- `verifySpecies1V8_monotone_tol`, `no_int_in_vartheta_bracket`: `[propext, Quot.sound]`
- `cubicPDeriv_pos_of_ge_rhoLo`, `vartheta_strict_mono_rat`: `[propext, Classical.choice, Quot.sound]`
- All audited `decide` tests: **no axioms**.
