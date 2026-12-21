# Pod L — PHASE 5 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-73`. Earlier ledgers remain valid.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P5-01 | size-22 pattern reduction | no size22 m has m_x>=3 (m0>=3 max19, m0>=4 max16; transitivity); all-{0,2} infeasible; m∈{0,1,2}, some1, WLOG m0=1 | w1/w3/w4 ILP | — | **EXACT** |
| P5-02 | deletion supports | 23 deletions of representative size-23 support: hom Q[S0']→comp(Q) UNSAT all23 (22 vertices,112–118 edges) | lead C++ test22_subsets | — | **EXACT finite** |
| P5-03 | non-extendable supports | lead example [0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47] clique-feasible not subset of any147 orbit support; hom UNSAT; removal orbits only subclass | lead/w4/w5 | — | **EXACT example** |
| P5-04 | w3 exhaustive enum | all Aut(Q)-orbits of m∈{0,1,2}, sum22, clique constraints, u0=1 via MILP no-good cuts; 67 orbits found/tested, all lifts H_m→comp(Q) UNSAT (max nodes27953<200k), 61 binary+6 nonbinary; completed=false | w3 `m22_enumerate.json` | enumeration not exhausted | **PARTIAL exhaustive** |
| P5-05 | w1 independent | own enum 44 orbits; union75 distinct with w3 (intersection36), all UNSAT; audited all67 w3 orbits UNSAT (66 in23–41 nodes, one~32.8k) | w1 compare_orbits/audit | partial | **PARTIAL exhaustive/audit** |
| P5-06 | w4 audit | expanded-domain lift CSP; 36 w3 reps retested UNSAT; formulation sound/complete conditional on completion; 21-set lower verified; no false bound in phase5 outputs | w4 outputs | — | **AUDIT OK** |
| P5-07 | w5 tests | 12 removal orbits +22 extra random binary orbits +11 m_x≥2 patterns, no lift (heuristic, not certificates) | w5 outputs | partial heuristic | **PARTIAL heuristic** |
| P5-08 | **21≤α(Q²)≤22** | unchanged rigorous interval; exact open {21,22}; no22-set; no proof α≤21 | this report | exact unknown | **RIGOROUS open** |
| P5-09 | theta | no multiplicative upper <θ(Q)=5.216754752740535; θ=θ′=Delsarte LP; fractional Haemers √21≤Θ(Q)≤H_f≤6.125 no d/s<5.21675; θ(G′)∈[20,27.21453] unsolved | w2 | open | **NEGATIVE/open** |
| P5-10 | H3 conditional | if ρ2(G⊠H)≤Cρ2(G)ρ2(H), C<θ(Q)/4=1.3041887 ⇒ Θ(Q)≤F2(Q)≤4C≤5<θ(Q); refutes equality route for Q not C7 upper; C=1 false, C≥5/4 forced, ratio1.25 | PodS Phase4; w2/w5 | H3 open | **CONDITIONAL** |
| P5-11 | all-n rates | α=21→√21=4.582575695; α=22→√22=4.690415760; both<θ(Q); threshold B³/7≈4.9438; no theta-rate family | w2/w5 | open | **EXACT conditional rates** |
| P5-12 | conditional one-way | Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7); contrapositive Θ(C7)<θ⇒Θ(Q)<θ(Q); converse not established | Phase3–5 | open | **PROVED one-way** |
| P5-13 | hygiene/retractions | Phase3 lead exact_alpha_q2_milp retracted; w5 heuristic coverage not exhaustive; no binaries/pycache/scratch left | w4/lead | — | **AUDITED** |

## Summary
- **New structural:** size-22 row-fibre patterns reduced to `{0,1,2}`,
  WLOG `m_0=1`; non-extendable binary supports exist; 75 distinct orbits
  (67 w3 +8 new w1) all lifts UNSAT; enumeration partial.
- **Rigorous unchanged:** `21≤α(Q²)≤22`; exact open `{21,22}`; no22-set;
  no proof21.
- **Open:** finish orbit enumeration; theta-tightness; H3; θ(G′);
  multiplicative functional <θ(Q); theta-rate family.
- **Bottom line:** no finite-only Θ claim; one-way conditional retained.
