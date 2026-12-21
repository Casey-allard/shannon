# Pod L — PHASE 7 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-86`. Earlier ledgers remain valid.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P7-01 | canonical union | all accessible phase5/6 sources canonicalize to **90 distinct Aut(Q)-orbits** of size-22 row-fibre patterns; orbit sizes294×73,147×16,98×1; 23,912 raw images | lead `known_union_all.json`; w1/w3/w4 | — | **EXACT canonicalization** |
| P7-02 | known lifts | all90 known orbits lift UNSAT independently (w3 max153 nodes); prior phases + w5 171 patterns exhaustive CSP UNSAT (335,601 nodes,max45,497,23.7s) | w3 `phase7_final.json`; w5 `p7_csp.json` | not orbit coverage | **EXACT for known** |
| P7-03 | LP with cuts | w1 LP relaxation all90 cuts =24.1538461538; not decisive | w1 `lp_with_cuts.*` | — | **EXACT LP value** |
| P7-04 | phase7 MILPs | w1 random/zero trials all HiGHS status13 kTimeLimit no x; w3 zero30/600s+random all timeouts/no primal, scipy status1; w4 random25s & zero180.9s kTimeLimit; lead random20s timeouts; **never status2 Infeasible**; no new orbit | w1/w3/w4/lead logs | enumeration incomplete | **TIMEOUT/NEGATIVE** |
| P7-05 | lead symmetry breaking | full Stab_Aut(Q)(0) lex-leader (order6,5 nonid;588 vars); all90 orbits have lex-valid m0≥1 image (90/90); 10,691 cuts; timed out at100s test cap; no certificate | lead `p7_sym.py`, `p7_sym_run.txt` | timeout | **VALID SB; TIMEOUT** |
| P7-06 | lead sampling | random-objective49-integer-variable MILP no cuts:87 trials,30 feasible,0 new orbits; raw greedy sampler no new; MCMC unit transfer0 accepted moves; raw DFS not finished/not used | lead outputs | suggestive only | **HEURISTIC NEGATIVE** |
| P7-07 | w5 patterns |171 unique feasible size-22 patterns exhaustive AC+MRV lift CSP all UNSAT; not canonical orbit complete | w5 `p7_csp.json` | partial set | **EXACT for171; partial overall** |
| P7-08 | **21≤α(Q²)≤22** | unchanged rigorous interval; exact open{21,22}; α(G′)∈[20,21]; no22-set; no proof α≤21 | this report | exact unknown | **RIGOROUS open** |
| P7-09 | H3 route | U1=4.0628815876049171,U2=4.0122175913084609 exact PSD upper certificates; α(Q²)≥21 ⇒ any H3 C satisfies C≥21/U2²=1.304518790972>θ(Q)/4 and Cρ₂(Q)≥21/U2=5.234013241329>θ(Q); H3⇒F₂<θ(Q) dead for all C; universal finite H3 open | w2 `phase7_summary.json`; Phase6 synthesis | theta-tightness open | **RIGOROUS closure of H3 route** |
| P7-10 | theta upper bounds | no new multiplicative upper<θ(Q)=5.216754752740535; θ=θ′=Delsarte LP; θ(G′)∈[20,27.214530150240957] unsolved; G_p best explicit Q6.398402>θ(Q); fractional Haemers √21≤Θ(Q)≤H_f≤49/8=6.125, no d/s<5.21675 | w2 README | open | **NEGATIVE/open** |
| P7-11 | rates/conditional | α21:√21=4.582575695,lift1029 rate3.1773805237,α(Q³)≥84,α(Q⁴)≥441,δ₂=0.2283533875; α22:√22=4.690415760,lift1078 rate3.2021115724,α(Q³)≥88,α(Q⁴)≥484,δ₂=0.1916083108; one-way Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established | w1/w2 | conditional | **EXACT conditional** |

## Summary
- **Phase7:** confirmed canonical90 orbits/all UNSAT; no new orbit; all MILPs timed out; no status2; LP with cuts24.1538461538 not decisive; symmetry-broken Stab0 model timed out; no22-set. Exact α(Q²) open in{21,22}; rigorous interval [21,22].
- **Theta:** H3 route dead for all C; universal finite H3 open; no new multiplicative upper<θ(Q); θ(G′) unsolved; fractional Haemers open.
- **Bottom line:** no finite-only Θ claim; one-way conditional retained; no completion claim.
