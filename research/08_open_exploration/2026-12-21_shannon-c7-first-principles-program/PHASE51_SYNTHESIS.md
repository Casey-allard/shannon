# Phase 51 synthesis — new n15 R_phi record .721743971163

**Date:** 2026-12-21. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-51 ledger: 35 entries, **0 solution claims**.

## New n15 R_phi record

The D141 optimized-order n12 record (R_phi `.569253308209`) tensored with a
hitting line (R_phi `.152490662954`) gives a valid n15 crystal:

`R_phi=.721743971163`, `R2=.422840446770`,
`R_J=.349594441602`, `R_full=.033949361750`, D423, rank5, all 16806
nonzero codewords hit.

This beats the old n15 record `.726389806580` by `.004645835417` (~0.64%),
but is still far above n9 `.429682791149` and above n12 `.569253308209`.
It is a tensor-product order improvement, not a non-product twist.

All 2401 n15 shears from D141 (s∈F7⁴) and 4,802 evaluations over eight
hitting lines were checked; no lower R_phi.  Best shear R2 `.378597394`
(positive).  n15 R_phi keeps increasing with n.

## n18

The current n18 record remains `.859365582298` (n9 C1², D1681).  The
n12-optimized⊕n6min product gives `.866100712543` (higher).  Valid
triangular twists (60 evaluated) are all above baseline.

Pod E’s original n18 twist claim of `.429682791149`/`.569253308209` was
an **invalid partial-D artifact**: it omitted nonzero-syndrome box
preimages.  The affected pod was actually D=2423, R_phi≈1.43457.  The
claim is retracted; corrected scans find no n18 improvement.

R_phi remains the sole live positive entropy relaxation, unproved
uniformly; no R_phi≤0.  No Θ(C7) bound moved.
