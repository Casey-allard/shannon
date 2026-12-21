# `p5_w21` — Species 1 Rational-Arithmetic Certificate Verifier (`Species1CertVerifier.lean`)

**Pod:** `pod5_lean`  
**Role:** Species 1 global-in-`d` dual certificate verifier (reusable Lean 4 rational-arithmetic checker)  
**Status:** `proved (Lean)` (verification infrastructure; `is_candidate: false`, `gate_passed: false`)  
**Lean version:** Pure standalone Lean 4.32.2 (`core`/`Init` only, zero imports, zero `sorry`, zero `native_decide`)

## Files
- Canonical staging module: `../staging/Species1CertVerifier.lean`
- Agent directory copy: [`Species1CertVerifier.lean`](Species1CertVerifier.lean)
- Compile + `#print axioms` output: [`compile_axioms.log`](compile_axioms.log)
- Metadata: [`submission.json`](submission.json)

## What Is Proved (Pure Lean 4.32.2 Kernel)
1. **Exact unreduced rational certificates (`RatCert`)** with strict denominator validity guard `den > 0` (`RatCert.isValid` / `RatCert.Valid`), rejecting zero denominators and negative-denominator sign flips.
2. **Exact `Int` cross-multiplication checkers with complete `Bool ↔ Prop` soundness theorems:**
   - `eqRat_eq_true_iff`, `leRat_eq_true_iff`, `beatsFrac_eq_true_iff`
   - `beatsDecay_eq_true_iff` (`m.den > 0 ∧ m.num * 7^d > 3^d * m.den`)
   - `beatsDecayWithMargin_eq_true_iff` (`m > (3/7)^d * (1 + epsNum / epsDen)`)
   - `beatsScaledDecay_eq_true_iff` (`m > (k - 1) * (3/7)^d`)
   - `checkSpecies1BeatDecay_iff` (`m4.Valid ∧ BeatsDecay 5 m5 ∧ BeatsDecay 6 m6 ∧ BeatsDecay 7 m7`)
   - `checkSpecies1List_iff` (arbitrary `(d, RatCert)` list checker)
3. **Structural & strengthening theorems:**
   - `beatsFrac_of_le`, `beatsDecay_of_le`, `checkSpecies1BeatDecay_mono` (lower-bound monotonicity)
   - `beatsFrac_equiv`, `beatsFrac_scale_cert_pos`, `beatsFrac_scale_rhs_pos` (positive scaling / unreduced fraction invariance)
   - `decay37_strict_anti` (`(3/7)^d > (3/7)^(d+1)` for all `d : Nat`), `decay37_not_beatsDecay`
   - `beatsDecay_of_beatsDecayWithMargin`, `checkSpecies1BeatDecay_of_margin`
   - `checkSpecies1BeatDecay_of_all4`
   - `beatsDecay_of_beatsScaledDecay` (for fixed level `k ≥ 2`)
4. **Exact decay constants verified by `decide`:**
   - `d = 4`: `3^4 / 7^4 = 81 / 2401` (advisory, matching `verify_candidate.py` v7 `advisory.d4_above_local_decay`)
   - `d = 5`: `3^5 / 7^5 = 243 / 16807`
   - `d = 6`: `3^6 / 7^6 = 729 / 117649`
   - `d = 7`: `3^7 / 7^7 = 2187 / 823543`
   - Exact `(3/7)^d * (1 + 1/10^9)` reduced thresholds at `d = 5, 6, 7`:
     `34714285749 / 2401000000000`, `104142857247 / 16807000000000`, `312428571741 / 117649000000000`.
5. **31 instantiated tests (15 positive `decide` + 1 derived positive, 15 negative `decide`) + `checkSpecies1BeatDecay_nonvacuous`:**
   - Positive: `+1` numerator beat at `d=5,6,7` with exact equality at advisory `d=4` (`d4AdvisoryBeats = false`), constant `1/10`, `(1/2)^d`, unreduced equivalent fractions, `m4 = 0/1`, exact boundary passes base checker, `+1` above `(1 + 1/10^9)` passes margin checker, `k=3` scaled decay at `d=5`, list checker `d=5..8`.
   - Negative: exact `(3/7)^d`, single-coordinate equality at each of `d=5,6,7`, `-1` numerator deficit at `d=7`, zero denominators at `d=4,5`, negative denominator `(-244)/(-16807)` at `d=5`, negative margin `-1/1` at `d=5`, faster decay `162/12005` at `d=5`, exact `(1 + 1/10^9)` boundary fails margin checker, `All4` rejects `d=4` equality and `0/1`, `k=3` scaled-decay equality, list checker `d=8` equality.

## Axiom Audit (`compile_axioms.log`)
- Compile command: `/opt/homebrew/bin/lean research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean/staging/Species1CertVerifier.lean`
- Exit code: `0` (zero errors, zero warnings).
- Axioms: only standard `[propext]` / `[propext, Quot.sound]` on general theorems; **zero axioms** on audited `decide` tests (`pos_tightPlusOne`, `pos_marginPlusOne_margin`, `neg_exactDecay`, `neg_negDenD5`, `neg_exactMarginBoundary_margin`, `checkSpecies1BeatDecay_nonvacuous`). Zero `sorryAx`, zero `Classical.choice`, zero `Lean.ofReduceBool`, zero `Lean.trustCompiler`.

## What Is NOT Proved / Killed / Scope Boundary
- **Not a $\Theta(C_7)$ candidate:** this module does not supply or certify any all-`7^d`-coordinate lower bound on a mathematical obstruction metric on `C_7^{⊠ d}`, and does not prove $\Theta(C_7) < \vartheta(C_7)$.
- **Note on `verify_candidate.py` v7 `STRICT_MARGIN`:** Python's `Fraction(1e-9)` evaluates to the exact IEEE-754 binary rational `4835703278458517 / 4835703278458516698824704`, which is strictly larger than the exact decimal `1 / 1000000000` encoded in `strictMarginNum / strictMarginDen`.
- **Closest obstruction bucket:** Bucket 27 (fixed-level Terwilliger / Lasserre-`k` local-conditioning `(3/7)^d` decay baseline). No closed assumption is claimed broken because this is a verifier for the baseline itself.
- **Killed/rejected inputs inside tests:** exact equality `(3/7)^d`, unnormalized negative/zero denominators, sub-`(1 + 1/10^9)` margin beats under `checkSpecies1BeatDecayMargin`, and `d = 5` faster-decay `162/12005`.
