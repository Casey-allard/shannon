# Pod L — PHASE 13 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-109`.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P13-01 | α(1,1,1,3)=15 | lower15 verified w1/w5; w1 no-16 feasibility kInfeasible148.4s,5629 nodes (264 free,8640 edges) | w1 `no16_1113.json`,`witness15_1113`; lead re-verified witness | — | **EXACT** |
| P13-02 | α(1,1,1,2)=15 | lower15 verified w1/w5; w1 no-16 kInfeasible244.9s,26301 nodes (270 free,8280 edges) | w1 `no16_1112.json`,`witness15_1112` | — | **EXACT** |
| P13-03 | α(0,1,2,3)=14 | w3 MILP kOptimal inc14 ub14 gap0,128.3s, witness14 | w3 `phase13_final.json` | — | **EXACT** |
| P13-04 | α(1,1,2,2)=14 | w3 MILP kOptimal14,347.4s; w1 no-16 kInfeasible85.2s (upper15 corroboration) | w3 `phase13_final.json`; w1 `no16_1122.json` | — | **EXACT** |
| P13-05 | α(0,1,1,3)=14 | w4 MILP kOptimal14,120.3s,witness14 | w4 `deg74_result.json` | — | **EXACT** |
| P13-06 | 14≤α(0,1,1,2)≤15 | lower14 w4 witness (lead re-verified0 conflicts); w1 no-16 kInfeasible149.0s,32594 nodes (274 free,8094 edges) ⇒≤15; no15 found | w1 `no16_0112.json`; w4 `deg68_result.json` | exact deg68 open | **certified bracket{14,15}** |
| P13-07 | no16-set in any six | w1 four no16 kInfeasible + w3 two exact14 | above | — | **EXACT** |
| P13-08 | α(C7⁴)=108 retraction | only108≤α(C7⁴)≤112 (Lean114); prior Phase12 upper15 via108 invalid/retracted P12-CORR-ALPHA108 | w2 README/phase13_audit | — | **RETRACTED/CORRECTED** |
| P13-09 | lead invalid model removed | initial flat MILP malformed rows gave α0/343 all-vertex; fixed proper starts/lower−inf verified valid14-set deg78 bad_pairs0 25s; not used for exact | lead `alpha_milp.py`, w2 audit | — | **CORRECTED** |
| P13-10 | lifts/consequences | 15→105-word C7⁴ rate3.201085873;14→98-word rate3.146346284; below3.2588407547; no Θ lower improvement;16 would lift112 none exists in six | w1/w5 lifts | α(C7⁴) exact open | **EXACT finite** |
| P13-11 | theta-tightness | Θ(Q_H)=θ(Q_H)=17.307456 open for six Lovász-tight; finite alpha14/15 finite gaps only; one-way Θ(Q_H)=θ(Q_H)⇒Θ(C7)=θ(C7); corridor unchanged; no finite-only Θ claim; Q_H² open | this report | open | **OPEN/conditional** |

## Summary
- **Closed all six requested intervals:** exact15 for (1,1,1,3),(1,1,1,2); exact14 for (0,1,2,3),(1,1,2,2),(0,1,1,3); [14,15] for (0,1,1,2). No16-set.
- **Retraction:** α(C7⁴)=108 not exact (only108–112); Phase12 upper15 via108 invalid.
- **Open:** deg68 exact; theta-tightness Q_H; Q_H²; α(C7⁴) exact.
