# Phase 72 synthesis — invalid lower-left-shear “records” refuted; n21/n24 hold

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-72 ledger: 32 candidate entries, **0 solution claims**.

## False records refuted

Pod S w2’s lower-left block-shear candidates claimed
n21 `.2509719250` (D873) and n24 `.3009471031` (D341), the latter with
apparently negative R2.  Pod V’s full-kernel audit showed the reported D
sets omitted cross-cancellation terms between block syndromes:

| case | claimed D | true D | true R_phi | true R2 |
|---|---|---|---|---|
| n21 | 873 | **7985** | **1.053620754892** | **+.702756553565** |
| n24 | 341 | **30869** | **1.284632506339** | **+.874244017332** |

The printed K matrices are rank7/8 and hitting-valid (823,542 / 5,764,800
nonzero words, bad0), but their true metrics are far **above** the current
records, not records and not negative-R2 evidence.  Pod S retracted the
claim; one “corrected” w5 file still had impossible Z/R_phi for n21 and is
also invalid; the true values above are independently verified by Pod V
and w1/w5 full MITM/brute.

## Late genuine n21 record

A late Pod E w1 output (landed after the pod reports) was independently
audited by Pod V and is a genuine **standalone non-product n21 record**:

- rank7, pivots [0,1,2,3,4,8,12], all 823,542 nonzero codewords hit,
  D=7317 (direct full-kernel MITM, not a factor product);
- **`R_phi=.9694505041325705–.9694505041328538`**,
  `R2=.610968499084` (>0, higher than the old n21 R2),
  `R_J=.448792456566` (lower), `R_full=−.419082599290` (more negative),
  `Ea=7.405797397545`, target `4.360997153262`,
  `Cfull=.019411015709757`.

This beats the previous n21 `.972639366614` by `.003188862481` (~.328%).
It remains positive and far above n9 `.429682791149`; no R_phi≤0 and no
negative R2.  The n24 record `1.1169961080014` is unchanged (this n21
factor does not improve n24).

## Search status and remaining records

Pod E w2’s completed 360 s n24 search (8 roles), Pod E w1/w3 guidance
(291/291 checks), Pod S’s valid order/edit searches and Pod V found no
genuine lower n21/n24 value.  Natural-order RREF neighborhoods, single
entries, orders and limited shears are local checks only.

Current records:
n21 **`.9694505041325705–.9694505041328538`** D7317 rank7;
n24 **`1.1169961080013877–.00145`** D22759 rank8.
No R_phi≤0, no new negative R2, no all-n proof.  R_phi remains the sole
live positive entropy relaxation.
