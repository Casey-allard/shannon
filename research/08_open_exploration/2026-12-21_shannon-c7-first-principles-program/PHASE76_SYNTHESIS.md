# Phase 76 synthesis — n21 order record .959411492901 and n24 1.111902155854

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V Phase-76 ledger: 35 candidate entries, **0 solution claims**.

## New n21 order record

A pure coordinate reorder (permutation
`[0,1,2,3,4,5,19,8,12,9,10,7,15,13,14,16,17,18,6,20,11]`) of the
D7633 structural code gives:

**`R_phi=.9594114929005704–.9594114929008537`**,
`R2=.6098371161027671–.6098371161031793` (positive),
`R_J=.43516182021203154–.4351791882640601`,
`Rfull=−.494143490134383`, `Ea=7.539485984017253`,
target `4.43972136265206`, `Cfull=.0193400370639718`.

rank7, pivots [0,1,2,3,4,5,13] (equivalent RREF presentations [0..5,12], [0..5,10], [0..5,14] are the same code), all 823,542
nonzero words hitting, D7633.  R_phi/R2/Rfull are order/gauge-invariant
at this level; R_J is order-sensitive (observed `.43516–.43528`).  This beats `.9606797317418057` by
`.00126823884123`, and **also lowers R2 by `.010002184014` and RJ by
`.001072434327`**, strictly dominating the previous structural record
on R_phi/R2/RJ (other metrics equal).  R2 is now also below the
original D7317 baseline `.611049131683`.

Two sign/order-equivalent RREF witnesses give the same R_phi/R2 but
the w1-state witness has slightly lower RJ by `.00001736805`.

## New n24 record from the order record

The new n21 order witness ⊕ line(1,2,3) gives:

**`R_phi=1.1119021558537812–1.111902155854235`**,
`R2=.6910883271907968–.6910883271914656` (positive),
`R_J=.5164130313012363–.5164130313024016`,
`Rfull=−.412892279045729`, `Ea=8.303733947128453`,
target `4.8897584096577775`, `Cfull=.011368986302899895`.

rank8, pivots [0,1,2,3,4,5,13,21], all 5,764,800 nonzero words hit,
D22899, Z10.509473441956604.  It strictly dominates the Phase-75 n24
record on every reported metric (equal Ea/target); it also improves
R2/RJ/Rfull over the old D22759 n24 record, with only Ea/target/D
higher.  It beats the Phase-75 n24 by `.00126823884133`.

Both records remain positive and far above n9 `.429682791149`; no
R_phi≤0 and no negative R2.  Pod S w4’s `genuine_below_baseline` JSON
flag was a rounding tie and is refuted; its secondary best-R2 candidate
(R2 `.559566258416` lower, R_phi `1.063611635368` worse) is not a
record.  These are finite stochastic/order records, not global optima
or all-n proofs.  R_phi remains the sole live positive entropy
relaxation.
