# Pod L — PHASE 12 POD REPORT: exact/certified α of m=4 quotient graphs

> **CORRECTION (Phase 13, P12-CORR-ALPHA108):** `alpha(C7^4)=108` is only a lower bound; authoritative record is `108 <= alpha(C7^4) <= 112` (Lean upper 114). Any upper `alpha(Q_H)<=15` derived from exact108 in this Phase-12 report is **RETRACTED**. Correct lift upper is 16. Phase 13 replaces intervals by direct MILP/B&B certificates without alpha(C7^4) input: alpha=15 exact for (1,1,1,3),(1,1,1,2); alpha=14 exact for (0,1,2,3),(1,1,2,2),(0,1,1,3); 14<=alpha<=15 for (0,1,1,2); no16-set.


**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-106` (`solve-p12-l`).
**Phase-12 dir:** `runs/phase12/pod_l_lower/`.
**Full report:** `PHASE12_RESULTS.md`; blocker: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

For the 343-vertex m=4 independent-line quotients `Q_H=C7^⊠4/H`:
- 400 projective lines, **360 independent**, **8** `Aut(D4)`-orbits
  (sizes24,48,48,32,32,32,48,96).
- **Lovász θ(Q_H)=θ(C7)^4/7=17.307456172184565 for SIX orbits**; Schrijver
  θ′ tight for **FIVE** (wildcard's five = θ′-tight; sixth deg68 has
  θ′=17.180196<θ). Other non-tight: deg62 θ=11.006916, deg74 θ=16.576864.
- **α(Q_H)≤15 for all Q_H**: an independent m-set lifts to a 7m-word code
  in C7^4; retained exact **α(C7^4)=108** ⇒7m≤108⇒m≤15 (stronger than θ
  upper17.307). No16/17-set exists.
- **Exact α=15 for three graphs:** `(1,1,2,3)` deg80 (w3 HiGHS MILP
  `kOptimal15`,78.3s; w1/w5 15-sets), `(1,1,1,3)` deg78 (w1 verified15;
  lead re-verified), `(1,1,1,2)` deg72 (w1/w5 verified15; w4 incumbent15).
- **Certified bracket 14≤α≤15 for three graphs:** `(0,1,2,3)` deg80,
  `(1,1,2,2)` deg76, `(0,1,1,2)` deg68 (w4 verified14; lead re-verified
  pairops on own graph); no15 found.
- **Lifts:** 15-set→105-word C7^4 code rate3.201085873; 14→98-word rate
  3.146346284; both below certified3.2588407547 (no Θ lower improvement).
- **Q_H² not attempted** (no16/17 witness/theta-rate signal).
- **Theta-tightness `Θ(Q_H)=θ(Q_H)` open**; finite α is finite gap only.
  One-way conditional: `Θ(Q_H)=θ(Q_H)` ⇒ lift ⇒ `Θ(C7)=θ(C7)`. Corridor
  unchanged; no finite-only Θ claim.

## Key evidence
- w1: `qH_orbit0..7.json`, `alpha_lower_type*`, lifts, line enumeration.
- w3: `alpha_quotients.json` kOptimal15 rep(1,1,2,3) 78.3s.
- w4: alpha_type0..4 verified witnesses (deg68 lower14, deg80rep0123
  lower14, deg72 15, deg62 α10).
- w5: `line_theta.json`, `m4_search.json`, witnesses/lifts (15-sets for
  rep1123 and rep1112; 14 for other three).
- w2: `qh4_orbits_theta.json` six-vs-five reconciliation, spectra/Aut.
- lead: independent 400/360 line/group enumeration, calibrated theta LP,
  re-verification of w1 deg78 set and w4 deg68 set, synthesis.

## Deliverables
Root: `PHASE12_RESULTS.md`,`BLOCKER.md`,`LEDGER.md`,`ROSTER.json`,
`POD_REPORT.md/json`; members c7-pod-l,c7-l-w1..w5: README, submission,
scripts, outputs. No binaries/pycache/scratch.

## Status
Phase12 complete. **Open:** three α∈{14,15} brackets; theta-tightness of
the six Q_H; Q_H²/asymptotic Θ(C7). No finite-only Θ claim; corridor
`3.2588407547461085≤Θ(C7)≤3.3176672073940954` unchanged.
