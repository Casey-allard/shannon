# Phase 32 synthesis — support-sharpened Jensen envelopes certify n9 R2 numerically

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-32 ledger: 31 entries, **0 solution claims**.

## Support bound and two-moment envelope

Each sequential conditional `q_i` has support at most 3, so
`C_i∈[1/3,1]` and `Y_i=−ln C_i∈[0,ln3]`.  (This does **not** apply to
`C_full`, which can be below 1/3.)

With `L=ln3`, the sharp mean+variance envelope rises to
`ΣG2=.019878462866`, but still fails the n9 baseline:
`R_J+ΣG2=−.000944107234<0`.

## Valid support-conditioned envelope

Conditioning on the support size s of each prefix class and using
`Y∈[0,ln s]` gives a valid strengthened envelope
`barG` via a two-stage Jensen argument.  At the n9 best-R2 crystal:

`ΣbarG=.027110716433`, actual gap `.027113328867`;
`R_J+ΣbarG=+.006288146333>0`,
so this numerically certifies `R2≥.006288146>0` at that crystal.

The same envelope is positive on all 13 listed crystal tests (minimum
n9 `.006288146`).  But the support-class masses and conditional moments
are **crystal-specific**; there is no distribution-free/uniform all-n
certificate and no interval/rational enclosure.

## Third-moment envelope at the n9 baseline

Using the extended Chebyshev/Hermite two-point formula for
`Y∈[0,ln3]` and the first three moments gives a conservative valid
lower bound

`R2 ≥ R_J+ΣG3_adj = .006262482274 > 0` (c3 `.000695831364`),

capturing 99.55% of the observed R2 `.006290758767`; the residual is
small three-atom slack.  This is a local float64 certificate at the
baseline only, not an all-crystal or all-n proof.  Raw unadjusted G3
values slightly exceeded actual gaps and were corrected downward.

No R2/R_phi counterexample exists.  R2 and R_phi remain the live entropy
targets, now with a genuine crystal-specific positive lower-bound
certificate for R2 at the tightest tested n9 point.
