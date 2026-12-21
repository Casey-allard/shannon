# Pod L — PHASE 8 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-90`.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P8-01 | histogram of known90 | a=0:84,a=1:3,a=2:1,a=3:2; no known a≥4; max|W| clique-cap2 =10 | lead counts; sa_hist MILP | — | **EXACT** |
| P8-02 | a=1 fixed-W | W rep{0}, cuts15, HiGHS kInfeasible 6.2s | lead `fixedW_a1.json` | — | **EXACT** |
| P8-03 | a=2 fixed-W | 10 Stab0 W reps, cuts0/6, all kInfeasible | lead `fixedW_a2.json` | — | **EXACT** |
| P8-04 | a=3 fixed-W | 198 Stab0 W reps, cuts0/6, all kInfeasible (10.8s total) | lead `fixedW_a3.json` | — | **EXACT** |
| P8-05 | no unknown a=1,2,3 | follows P8-02..04; W fixed up to Aut(Q), u binary49 | this report | — | **PROVED computer-assisted** |
| P8-06 | a=0 binary | 84 known binary orbits;49 binary vars,10142 sparse cuts, kTimeLimit55s | lead `binary_result.json` | MILP timeout | **OPEN** |
| P8-07 | a≥4 | known0; fixed-hist SA a4..11 bestP a4:2,a5:3,a6:3,a7:4,a9:5,a10:5; no feasible | lead `sa_hist` | no proof infeasibility | **OPEN heuristic** |
| P8-08 | all-pattern SA | lead >10.2M steps zero-penalty only known (18744 checks); w5 914 chains/2.237M steps0 new | lead/w5 logs | heuristic | **NEGATIVE heuristic** |
| P8-09 | w3 raw count | 23912 distinct=exact known90 images; all valid; custom B&B prototypes unfinished | w3 `known_raw_verification.json` | no exhaustion | **EXACT count; B&B open** |
| P8-10 | w1/w4 MILPs | long highspy runs kTimeLimit no primal; no status2; no new orbit | w1/w4 outputs | — | **PARTIAL/timeouts** |
| P8-11 | **21≤α(Q²)≤22** | unchanged rigorous interval; α(G′)∈[20,21]; exact open{21,22}; no22-set; no full proof α≤21 | this report | a0,a≥4 open | **RIGOROUS open** |
| P8-12 | theta/H3 | no new multiplicative upper<θ(Q)=5.216754752740535; θ=θ′=Delsarte LP; θ(G′)∈[20,27.21453015] unsolved; fractional Haemers √21≤Θ(Q)≤H_f≤6.125 no d/s<5.21675; H3 route dead for all C via U1=4.0628815876,U2=4.0122175913; universal finite H3 open | w2; Phase6 synthesis | open | **negative/rigorous closure** |
| P8-13 | rates/conditional | α21:√21=4.582575695,lift1029 rate3.1773805237,α(Q³)≥84,α(Q⁴)≥441,δ₂=0.2283533875; α22:√22=4.690415760,lift1078 rate3.2021115724,α(Q³)≥88,α(Q⁴)≥484,δ₂=0.1916083108; one-way Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established | w1/w2 | conditional | **EXACT conditional** |

## Summary
- **New exact:** no unknown size-22 row-fibre orbits with a=#twos in{1,2,3} (all fixed-W MILPs infeasible). Known raw count23912 valid.
- **Open:** a=0 binary (49-var MILP with10142 cuts times out); a≥4 (no feasible found, unproved). No new orbit; no22-set.
- **Theta:** H3 route dead for all C; universal finite H3 open; no new multiplicative upper<θ(Q); θ(G′) unsolved; frac Haemers open.
- **Bottom line:** rigorous interval [21,22]; no finite-only Θ claim; no completion claim.
