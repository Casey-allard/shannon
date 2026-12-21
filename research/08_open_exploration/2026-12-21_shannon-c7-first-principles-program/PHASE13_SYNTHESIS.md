# Phase 13 synthesis — m=4 quotient α closures; m=5 screening

**Date:** 2026-12-21. **Team:** Pods L,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-13 ledger: 36 entries, **0 solution claims**.

## m=4 θ-tight quotient independence numbers

All six θ-tight 343-vertex quotient graphs now have α≤15 by direct MILP
certificates independent of `α(C7^4)`:

| rep | α |
|---|---|
| (1,1,2,3), deg80 | **15 exact** |
| (0,1,2,3), deg80 | **14 exact** |
| (1,1,2,2), deg76 | **14 exact** |
| (1,1,1,3), deg78 | **15 exact** |
| (1,1,1,2), deg72 | **15 exact** |
| (0,1,1,2), deg68 | **{14,15}** (14≤α≤15; exact open) |

Non-tight: `(0,0,1,2)` exact α=10; `(0,1,1,3)` exact α=14.
No 16-set exists in any of the six.  The α=14/15 finite gaps remain far
below `theta(Q_H)=17.307456…`; theta-tightness of the six is still open.
If any one of the six has `Θ(Q_H)=θ(Q_H)`, lift gives `Θ(C7)=θ(C7)`.

The previously claimed α=15 for `(1,1,1,3)` and `(1,1,1,2)` via
`α(C7^4)=108` was invalid; those are now exact via direct no-16 MILP
certificates.  The authoritative record remains
`108≤α(C7^4)≤112` (Lean 114), not `α(C7^4)=108`.

## m=5 line quotients (negative screening)

There are 2,801 projective lines in F7^5, of which 2,680 are independent
and split into 14 signed-permutation orbits.  Each quotient has 2401
vertices.  With target `θ(C7)^5/7=57.4203797859…`:

- 12 of 14 are θ-tight numerically;
- 2 non-tight: R00 θ=36.51728 (=θ³), R05 θ=54.99652;
- verified ILS α lower bounds are only 28–38, with certified α/θ lower
  ratios .627–.767.  No candidate is close to θ; exact α is open.

The m=6 structured quotient `H3⊕H3` is `Q3⊠Q3` with target
`θ^6/49=27.2145301502`, exact α=21 (from α(Q3²)=21), ratio .772.
`K49⊠C7²` has ratio .9085 but θ=11.0069 far below the required target.
No promising higher quotient was found.

## Carried

`α(Q_H²)=21` exact finite remains valid.  No all-`n` theta-tightness
certificate exists for any quotient candidate; no Θ(C7) bound or finite-only
promotion.
