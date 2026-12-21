# Pod L — PHASE 6 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-79`. Earlier ledgers remain valid.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P6-01 | phase5 canonical set | w3 67 + w1 44, intersection36 →75 distinct Aut(Q)-orbits; orbit sizes294×63,147×11,98×1 (20,237 images) | lead `known_orbits75.json`; w1 | — | **EXACT canonicalization** |
| P6-02 | w1 resumed MILP | seeded75 (8,996 cuts), added cuts all m0=1 images (full Aut294); found11 new orbits labels76..86 all lifts UNSAT (23 nodes); last status0 orbit86, next interrupted | w1 `resume_state.json`, `resume_log.txt` | enumeration incomplete | **PARTIAL** |
| P6-03 | w4 independent | seed84 canonical, found new to own known_orbits90/cuts10691/new6 elapsed137s, all lifts UNSAT, completed=false | w4 `full_known_status.json` | partial (own count) | **PARTIAL** |
| P6-04 | w3 resumed | found orbit76 UNSAT then 120s HiGHS timeout; earlier `completed:true` was misclassification `(status!=0 or x is None)`; retracted/corrected completed=false,last_status3; test_remaining shows further valid orbit | w3 `m22_resume_final.json`; PodV audit | retraction corrected | **RETRACTED completion; partial76** |
| P6-05 | w5 | collected145 unique feasible patterns from all sources; exhaustive AC+MRV lift CSP all UNSAT (43,793 nodes, max40,097,10.3s); not canonical complete orbit enumeration | w5 `exhaustive_csp.json` | partial set coverage | **EXHAUSTIVE for145; partial overall** |
| P6-06 | lead | built known75; resumed MILP cuts all75 (20,237 rows); fixed w−u sign; found new orbits leadp6 2 + leadlast1 all UNSAT; C++ DFS prototypes unfinished (67M nodes/27s no sol), not used; binaries deleted | lead scripts/outputs | — | **EXACT checks/partial** |
| P6-07 | canonical union at wrap | w3p5 67,w1p5 44,w3p6all76,w4p6new6,w1p6new11,leadp6 2,leadlast1 → **88 distinct orbits**, all lifts UNSAT | w1 `final_union_orbits.json` | MILP never status2 | **PARTIAL coverage only** |
| P6-08 | **21≤α(Q²)≤22** | unchanged rigorous interval; α(G′)∈[20,21]; exact open {21,22}; no22-set; no proof α≤21 | this report | exact unknown | **RIGOROUS open** |
| P6-09 | theta | θ(Q)=5.216754752740535; θ(G′)∈[20,27.21453] unsolved; θ=θ′=Delsarte LP; fractional Haemers √21≤Θ(Q)≤H_f≤6.125, no d/s<5.21675; no new multiplicative upper<θ(Q) | w2 `phase6_audit.json` | open | **NEGATIVE/open** |
| P6-10 | H3 corrected | ρ2(Q)≤4.0065661 numerical not exact PSD; exact disjunction ρ2(Q)≥4.0987803 OR H3 C≤5/4 fails; universal C≥5/4; if ρ2(Q)=4 then C≥21/16=1.3125; numeric C≥1.30820158; size-dependent bound proved; H3 C≤5/4 ⇒ F2(Q)≤5.123475375<θ(Q) (Q equality route only) | w2/PodS Phase5 | H3 open | **CORRECTED conditional** |
| P6-11 | rates/one-way | α21:√21=4.582575695,lift1029 rate3.1773805237,α(Q³)≥84,α(Q⁴)≥441,δ2=0.2283533875; α22:√22=4.690415760,lift1078 rate3.2021115724,α(Q³)≥88,α(Q⁴)≥484,δ2=0.1916083108; one-way Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established | w2/w1 | conditional | **EXACT conditional** |

## Summary
- **New since Phase5:** resumed MILP found >13 new orbits; canonical cross-source union **88 distinct orbits**, all lifts UNSAT. w4 own count90; w116? details above. No SAT lift, no 22-set, **no MILP infeasibility**.
- **Rigorous unchanged:** `21≤α(Q²)≤22`; exact open {21,22}.
- **Retraction:** w3 completed:true retracted; corrected to timeout/incomplete.
- **Open:** finish orbit enumeration (status2 certificate); theta-tightness; H3; θ(G′); multiplicative functional<θ(Q); theta-rate family.
- **Bottom line:** no finite-only Θ claim; one-way conditional retained.
