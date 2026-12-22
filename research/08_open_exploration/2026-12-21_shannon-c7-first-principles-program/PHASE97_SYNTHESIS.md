# Phase 97 synthesis — recursive closure extended to n9999

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; recurrence records extended; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-97 ledger: **19 entries, 0 solution claims**.

## Closure extension

The exact F2+additive Pareto recurrence of Phase 96 was extended:

- **No change at n≤300**; the 84 Phase-96 records and all bases remain.
- Every multiple of 3 from **n303 through n9999** (3,233 lengths) has a
  new recurrence-optimum record, strictly below the extended
  additive-only baselines.  These are new extension records; there were
  no prior Phase-96 records above n300.
- The recurrence is exact/high-precision verified through **n600**
  (Decimal180; independent 193-row agreement).  The same Decimal180
  recurrence extends to n10000 with independent float/Decimal
  cross-checks; rows above 600 are not individually materialized as
  explicit K/D proofs.

Samples:

- n303 **`13.671244121418216718…`** (rank101)
- n600 **`27.061922371273042778…`** (rank200)
- n9999 **`450.726958034636180249…`** (rank3333)

The recurrence minimizes (R,pmax) via additive sums/pmax maxima and
F2 `R'=R_B+R_A0−δ_A pmax_B`; details and construction recipes are in
the Pod V receipts (D values recursively defined).

## Fixed point and recurrence rate

Both n21 and n12 maps share the least fixed point
**`p*=0.5260475418008435153238…`** (n21 active k13, n12 active k10).
At p* the recurrence increments per added n21 block give
**`0.045075458809145327895…` per vertex** (n21 tower), versus
`0.046434984543479870008…` for n12.  Finite R_phi/n falls toward this
from above (n300 .0451491128252 → n600 .0451032039521 → n9999
.0450772035238).

Pod E w2 also reports an inductive proof that, under this recurrence,
`inf_n R(n)/n = γ21` (not attained); residue constants and an eventual
period-21 tower through n9999 were derived.  This is a statement about
the **R_phi recurrence only**, not a lower bound on `−ln α` or on
Shannon capacity, and no `Θ(C7)` or corridor bound follows from it.
No `R_phi≤0`; R_phi remains the sole live positive entropy relaxation.

## Alternatives

Only ±1 cosets of n21/n12 are below their zero coset; c=2..6 lose.
Rank1/multi-column tests on nested records found no verified lower
(rounding ties or worse; an apparent n45 1.925 formula artifact was
withdrawn).  Large-B multi-column searches were not exhaustive.
