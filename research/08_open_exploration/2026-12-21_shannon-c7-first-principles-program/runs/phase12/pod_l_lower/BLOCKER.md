# Pod L — PHASE 12 RESULT/BLOCKER: m=4 quotient alphas; three exact15, three [14,15]; theta-tightness open

> **CORRECTION (Phase 13, P12-CORR-ALPHA108):** `alpha(C7^4)=108` is only a lower bound; authoritative record is `108 <= alpha(C7^4) <= 112` (Lean upper 114). Any upper `alpha(Q_H)<=15` derived from exact108 in this Phase-12 report is **RETRACTED**. Correct lift upper is 16. Phase 13 replaces intervals by direct MILP/B&B certificates without alpha(C7^4) input: alpha=15 exact for (1,1,1,3),(1,1,1,2); alpha=14 exact for (0,1,2,3),(1,1,2,2),(0,1,1,3); 14<=alpha<=15 for (0,1,1,2); no16-set.


**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-106`.
**Object:** `Q_H=Cay(F7^4/H,S_H)` on343 vertices for independent lines
`H≤F7^4` (`H∩D4^×=∅`); degree62–80.

## Classification
400 lines →360 independent →8 B4-orbits (sizes24,48,48,32,32,32,48,96).
**Lovász θ=17.307456172184565 for SIX orbits** (deg68,80,80,76,78,72);
**Schrijver θ′ tight for FIVE** (not deg68: θ′=17.180196; deg74 θ′=15.367025;
deg62 θ=11.006916). Wildcard "five" = θ′-tight.

## Certified alpha (six Lovász-tight)
- **α=15 exact:** `(1,1,2,3)` deg80 (w3 HiGHS kOptimal15 78.3s; w1/w5
  lower15); `(1,1,1,3)` deg78 (w1 verified15, lead re-verified; upper15);
  `(1,1,1,2)` deg72 (w1/w5 verified15; w4 incumbent15; upper15).
- **14≤α≤15:** `(0,1,2,3)` deg80 (w1/w4/w5 lower14); `(1,1,2,2)` deg76
  (w1/w5 lower14); `(0,1,1,2)` deg68 (w4 verified14, lead re-verified).
- **α≤15 for all Q_H:** lift m-set→7m words C7^4; retained exact
  α(C7^4)=108 ⇒7m≤108⇒m≤15 (stronger than θ17.307). No16/17 exists.
- Other non-tight: deg62 θ=11.006916 (w4/w1 α=10 exact); deg74 θ=16.576864
  (α not exhaustively computed).

## Lifts
15-set→105-word C7^4 code rate3.201085873; 14→98 words rate3.146346284;
both below3.2588407547. No Θ lower improvement; Q_H² not attempted.

## Theta-tightness / asymptotic
`Θ(Q_H)=θ(Q_H)=17.307456` OPEN for six quotient graphs; finite α is a
finite gap only. One-way conditional: `Θ(Q_H)=θ(Q_H)` ⇒ lift
`Θ(C7)^4≥7Θ(Q_H)=θ(C7)^4` ⇒ `Θ(C7)=θ(C7)`; converse not proved. Corridor
unchanged `3.2588407547461085≤Θ(C7)≤3.3176672073940954`. No finite-only Θ
claim.

## Remaining
1. Decide α∈{14,15} for deg80 rep0123, deg76, deg68 (find15-set or prove
   ≤14 via MILP/bitset B&B/CP).
2. `Q_H²`/code search if a 16/17 signal (currently none).
3. Theta-tightness of Q_H all-n; asymptotic Θ(C7).
