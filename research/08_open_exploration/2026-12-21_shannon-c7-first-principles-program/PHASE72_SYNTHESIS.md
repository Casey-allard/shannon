# Phase 72 synthesis — invalid lower-left-shear “records” refuted; n21/n24 hold

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-72 ledger: 31 candidate entries, **0 solution claims**.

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

## Search status and records

Pod E w2’s completed 360 s n24 search (8 roles), Pod E w1/w3 guidance
(291/291 checks), Pod S’s valid order/edit searches and Pod V found no
genuine lower n21/n24 value.  Natural-order RREF neighborhoods, single
entries, orders and limited shears are local checks only.

Current records unchanged:
n21 **`.9726393666136804–.9726393666137`** D6207 rank7;
n24 **`1.1169961080013877–.00145`** D22759 rank8.
No R_phi≤0, no new negative R2, no all-n proof.  R_phi remains the sole
live positive entropy relaxation.
