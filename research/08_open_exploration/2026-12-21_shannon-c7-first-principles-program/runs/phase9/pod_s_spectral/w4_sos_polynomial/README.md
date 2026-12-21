# Phase 9 / W4 — SOS/polynomial dual attempts for the u1 collision bound

**Worker:** `c7-pod-s/c7-s-w4` (task-93, tree-6be26c8968d658d3)
**Write scope:** `runs/phase9/pod_s_spectral/w4_sos_polynomial/` only.

## Null result (no proof, no counterexample)

Target: prove (or refute) `||p||² ≤ 7^{-2n/3}` for
`P_n={p≥0, sum p=1, \hat p(ξ)=0 ∀ξ∈B^n\{0}}`, `B={0,±1,±2}`, at `u1`.
No proof or counterexample obtained.

### What was established

1. **n=1 is proved analytically.** Writing
   `p_x=(1/7)(1+2ρ cos(2π·3x/7−φ))`, among the 7 equally spaced angles one lies
   within `π/7` of `π`, giving `ρ≤1/(2cos(π/7))=u1`. Therefore
   `||p||²=(1+2ρ²)/7 ≤ (1+2u1²)/7 = 0.2308510081 < 7^{-2/3}=0.2732758833`.
   This is attained by the p1 vertex (`ρ=u1,φ=0`); entropy `1.527638 > 1.297273`.
2. **Exact obstruction to the naïve PSD-multiplier/SOS degree-2 certificate.**
   On the affine face `A p=b`, any certificate of the form
   `C0−||p||² = p^T(-I+A^T H A)p + const` with `M=-I+A^T H A ⪰0` is impossible:
   `ker(A)` has dimension `7^n−5^n = 2,24,218` (n=1,2,3), and for nonzero
   `v∈ker(A)`, `v^T M v = −||v||² <0`. (SCS also reported infeasible for n=1,2;
   CLARABEL inaccurate.) Thus a proof must use the positivity inequalities
   `p_x≥0` (copositive multipliers), higher-degree SOS, or entropy/nonlinear
   structure. PSD multipliers of equality constraints alone cannot work.
3. **Equivalent copositive geometry.** With `p=u+z`, `u=1/7^n`,
   `z∈V` (Fourier zero-mode subspace dim `7^n−5^n`), positivity is
   `z_x≥−7^{-n}`, and the target is `max(||z||²) ≤ 7^{-2n/3}−7^{-n}`. This is a
   convex quadratic maximization over a polytope (copositive QP). No explicit
   copositive/SOS certificate was found for n≥2.
4. **Other relaxed routes fail.**
   - max atom `p_x≤θ^{-n}` gives only `H≥n logθ=1.199n` and max-atom LP is sharp
     at `θ^{-n} > 7^{-2n/3}`;
   - Phase-8 autocorrelation LP relaxation (`r≥0` positive-definite Fourier
     supported in Z) also maxes at `θ^{-n}`; linear Fourier positivity insufficient;
   - `W^{⊗n}p=θ^{-n}1` gives `p^T W p=θ^{-n}` and
     `||p||²=θ^{-n}−offdiag_energy`; no simple Cauchy/spectral bound found
     because `W` kills zero modes;
   - Rényi-2 uncertainty `H_2(p)+H_2(π)≥nlog7` is equality-tight at p_H but
     `H_2(π)` can exceed `(1/3)nlog7` (n=1 p1 Fourier support3), so insufficient;
   - Alon–Füredi polynomial method only covers the linear `K^⊥` subclass
     (`dim K≤n/3`); nonlinear vertices exist (n=2 p2 support21 nonuniform).
5. **Evidence n≤3 (Phase 8 carried):**
   n1 `max ||p||²=.230851<.273276`; n2 sampled max `.063173<.074680`
   (min H=2.846534>2.594547); n3 p_H `||p||²=1/49=7^{-2}` equality, random
   vertices H≥4.43>3.89182; no violation.

**Status:** unproved missing lemma
`||p||₂² ≤ 7^{-2n/3}` (⇔ `H₂≥(2/3)n log7`, ⇒ `H≥(2/3)nlog7` ⇒ face TRMI(1/16)
with ratio ≥.0817265571). No finite-only Θ(C7) claim.

## Files

- [scripts/01_sos_attempts.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_s_spectral/w4_sos_polynomial/scripts/01_sos_attempts.py>)
- [outputs/01_sos_attempts.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_s_spectral/w4_sos_polynomial/outputs/01_sos_attempts.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_s_spectral/w4_sos_polynomial/submission.md>)

All prior dirs read-only; no git/installs/pycache/protected paths.
