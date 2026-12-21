# p5_w20 — Species 2 Finite-Poset Rational Certificate Verifier

Standalone pure Lean 4.32.2 (`Init` only, zero external imports) verification module:
- Staging path: [`../staging/Species2CertVerifier.lean`](../staging/Species2CertVerifier.lean)
- Local copy (byte-identical): [`Species2CertVerifier.lean`](Species2CertVerifier.lean)
- Compile & axiom log: [`lean_compile.log`](lean_compile.log)

**Not a candidate upper bound for $\Theta(C_7)$.** This is reusable verification infrastructure (`is_candidate: false`, `gate_passed: false`).

## What Is Proved (Pure Lean 4.32.2, zero `sorry`/`admit`/`native_decide`)

1. **Exact unreduced rationals `RatQ`** over core `Int` / `Nat` with `DecidableRel` cross-multiplied `eqv`, `le`, `lt` and order/multiplication lemmas.
2. **Reusable checker `checkSpecies2Cert cert vtUB vtCompLB`** verifying all 3 Species 2 gates + complement duality on the 9 required values (`Kbar2`, `Kbar3`, `Kbar4`, `C5`, `C7`, `Cbar7`, `C5sq`, `C7sq`, `C7xCbar7`):
   - Gate 1: `2 ≤ Kbar2`, `3 ≤ Kbar3`, `4 ≤ Kbar4`, `0 ≤ C5`, `0 ≤ C7`, `0 ≤ Cbar7`, `C5sq ≤ C5^2`, `C7sq ≤ C7^2`, `C7xCbar7 ≤ C7 * Cbar7`.
   - Gate 2: `5 ≤ C5^2` (exact rational equivalent of `C5 ≥ √5` given `0 ≤ C5`).
   - Gate 3: `C7 < vtUB` and `vtCompLB < Cbar7`.
   - Complement duality: `7 ≤ C7 * Cbar7`.
3. **Two concrete wrappers**:
   - `checkSpecies2CertDefault`: checks the prompt literals `33176672073940954 / 10^16` and `2109916264174742 / 10^15`.
   - `checkSpecies2CertSound`: checks strictly inner-safe thresholds `33176672073940953 / 10^16 < ϑ(C₇)` and `2109916264174743 / 10^15 > ϑ(C̄₇)`.
   - `checkSpecies2CertSound_implies_default` proves soundness implies default.
4. **Soundness, completeness & complement-duality theorems**:
   - `checkSpecies2Cert_sound` / `checkSpecies2Cert_complete` (`[propext]`).
   - `complement_duality_forces_comp_gt` (`[propext, Quot.sound]`): for `0 ≤ C̄₇`, `7 ≤ C₇·C̄₇`, `0 < vt`, `vt·vtc = 7`, `C₇ < vt → vtc < C̄₇`.
   - `theta_enclosure_for_rational_in_bracket` and `sound_cert_beats_c7_bracket` (`[propext, Quot.sound]`): connects `cosPi7PolyHom(c) = 8c³ - 4c² - 4c + 1` sign change on `(900968867902419126/10^18, 900968867902419127/10^18)` to strict separation from `7c/(1+c)` and `(1+c)/c`.
5. **Extended Gate-v7 checker `checkSpecies2CertV7`**: checks the additional `α` lower bounds and co-homomorphism monotonicities (`P3`, `C4`, `P6`, `C9`, `Pet`, `Cbar7 ≤ C5 ≤ C7`, `P3 ≤ Kbar2`, `C4 ≤ Kbar2`, `P6 ≤ Kbar3`, `P6 ≤ C7`).
6. **Pure-kernel `decide` unit tests** (zero axioms):
   - Positive **synthetic** test `syntheticPassCert` (`Kbar2=2, Kbar3=3, Kbar4=4, C5=9/4, C7=33/10, Cbar7=213/100, C5sq=5, C7sq=10, C7xCbar7=7`; `C5^2 = 81/16 ≥ 5`, `C7^2 = 1089/100 ≥ 10`, `C7*Cbar7 = 7029/1000 ≥ 7`) passes `checkSpecies2CertSound`, `checkSpecies2CertDefault`, and `checkSpecies2CertV7`.
   - 9 negative controls catching Gate 1 validity, Gate 1 submultiplicativity, Gate 2 `C5 < √5`, negative-`C5` sign trap, Gate 3 `C7`, Gate 3 `Cbar7`, complement duality (`3.30 * 2.12 = 6.996 < 7`), Lovász-boundary equality, and Gate-v7 `P6 > Kbar3`.

## What Is NOT Proved / Scope Boundaries

- Does **not** prove global `G ⊠ H` submultiplicativity or global co-homomorphism monotonicity for any graph functional; only verifies finite rational inequalities on the certificate record.
- Does **not** prove analytic IVT connecting `cos(π/7)` (as a real number in `ℝ`) to the rational root bracket `(cosPi7Lo, cosPi7Hi)` since core Lean 4 has no `Real.cos` (zero Mathlib). The rational polynomial sign change and rational monotonicity lemmas are proved purely in core Lean.
- `syntheticPassCert` is a unit test only, not a real Species 2 graph functional.

## Closest Obstruction Buckets

- **Bucket 3 (Hilbert-Space / PSD / Orthogonal Rep):** Lovász `ϑ` is explicitly encoded as a rejected boundary control (`neg_lovasz_boundary_rejected`).
- **Bucket 27 (Fixed-Level Terwilliger / Lasserre-k):** This module is verification infrastructure, not a hierarchy relaxation.

## Reproduce

```bash
/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/Species2CertVerifier.lean
```
Expected: exit code `0`, zero warnings, `#print axioms` shows only `propext` and `Quot.sound` (no axioms for any `decide` theorem).
