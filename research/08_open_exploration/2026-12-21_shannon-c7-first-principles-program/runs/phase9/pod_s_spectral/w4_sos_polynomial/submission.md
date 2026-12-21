# Submission — c7-pod-s/c7-s-w4, Phase 9 (task-93)

**Scope:** `runs/phase9/pod_s_spectral/w4_sos_polynomial/` only. Prior dirs read-only.

## Result (null: no proof, no counterexample)

Attempted SOS/polynomial/Fourier-positivity proof of `||p||²≤7^{-2n/3}` for `p∈P_n` at u1. No proof/counterexample.

Established:
1. **n=1 analytic proof:** `p_x=(1/7)(1+2ρcos(2π·3x/7−φ))`; one of 7 angles within π/7 of π ⇒ `ρ≤1/(2cos(π/7))=u1` ⇒ `||p||²≤(1+2u1²)/7=.2308510081 < .2732758833=7^{-2/3}`; attained by p1.
2. **Exact obstruction to naive PSD-multiplier SOS:** any `C0−||p||²=p^T(−I+A^THA)p+const` with `−I+A^THA⪰0` is impossible since `ker(A)` has dim `7^n−5^n=2,24,218` and the form is `−||v||²<0` on nonzero `v∈ker A`. Thus proof must use `p≥0` copositivity/higher-degree SOS/entropy.
3. Equivalent copositive QP: `p=u+z`, `z∈V` zero-mode subspace, `z_x≥−7^{-n}`, maximize `||z||²`; no explicit certificate n≥2.
4. Other routes fail: max atom `p_x≤θ^{-n}` gives only `nlogθ=1.199n`; max-atom and Phase-8 autocorrelation LPs both max at `θ^{-n}>7^{-2n/3}`; `W^⊗n p=θ^{-n}1` gives `||p||²=θ^{-n}−offdiag_energy` with no simple bound; Rényi uncertainty insufficient; linear Alon–Füredi only covers linear `K^⊥` subclass.
5. Evidence n≤3 satisfies bound; n3 p_H equality `1/49=7^{-2}`.

Missing lemma: `||p||₂²≤7^{-2n/3}` for all `p∈P_n`. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`; `scripts/01_sos_attempts.py`; `outputs/01_sos_attempts.json`.
