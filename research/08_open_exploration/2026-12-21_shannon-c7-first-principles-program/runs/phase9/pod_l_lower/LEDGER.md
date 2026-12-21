# Pod L — PHASE 9 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-94`.

| id | claim | facts | checks | blocker | status |
|---|---|---|---|---|---|
| P9-01 | a=1,2,3 no unknown | Phase8 fixed-W binary MILPs: a1(1rep,15cuts),a2(10),a3(198) all kInfeasible | lead phase8; w4 audit | — | **EXACT (Phase8)** |
| P9-02 | a≥4 infeasible | max_twos MILP kOptimal max a=3; w3 84.9s witness16 ones+3 twos; lead independent91.7s histogram{0:30,1:16,2:3} | w3+lead | — | **EXACT double-reproduced** |
| P9-03 | binary normalization | |U|=22 not divisible7 ⇒ exists x∈U with x+e1∉U; translate x→0 gives u0=1,u1=0 | exact argument | — | **EXACT** |
| P9-04 | binary a=0 infeasible outside84 | 49 binary vars,1379 clique rows,6763 cuts; w1 HiGHS kInfeasible247.4s,nodes18038,primal0,has_x false | lead independently computed same6763 cuts | PodV audit CONFIRMED | **EXACT certificate** |
| P9-05 | only known90 patterns | a0+a1..3+a≥4 exhaustive; known raw count23912 valid | phase7 w3/w5; lead | — | **EXACT** |
| P9-06 | all90 lifts UNSAT | w3 all90 max153 nodes; w5 171 patterns exhaustive AC+MRV all UNSAT | w3/w5 phase7 | — | **EXACT verified** |
| P9-07 | **α(Q²)=21** | lower verified21-set (210pairs0conflicts); upper21 from no unknown patterns+no lifts | this report | PodV audit CONFIRMED | **EXACT computer-assisted** |
| P9-08 | finite consequences | α(Q²)=21,α(G′)=20,Θ(Q)≥√21=4.582575695,lift1029 rate3.1773805237,α(Q³)≥84,α(Q⁴)≥441,δ₂≥0.2283533875 | this report | finite only | **EXACT finite** |
| P9-09 | theta-tightness | Θ(Q)=θ(Q)=5.216754752740535 OPEN; θ(Q²)=27.214530150240957; θ=θ′=Delsarte LP; θ(G′)∈[20,27.21453015] unsolved; fractional Haemers √21≤Θ(Q)≤H_f≤6.125 no d/s<5.21675; G_p6.398402 | w2; Phase6 synthesis | open | **OPEN** |
| P9-10 | H3/conditional | H3 route dead for all C via exact U1=4.0628815876,U2=4.0122175913 and α≥21; universal finite H3 open; one-way Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7), converse not established; corridor unchanged | w2; Phase6 synthesis | open | **rigorous closure/conditional** |

## Summary
- **EXACT:** α(Q²)=21 (computer-assisted; PodV audit CONFIRMED). Chain: a=1,2,3 excluded (Phase8); a≥4 infeasible max_a=3 optimal (w3+lead); binary a=0 kInfeasible (w1,6763 cuts); only known90 patterns; all lifts UNSAT; verified21-set.
- **Finite consequences:** √21=4.582575695, lift1029 rate3.1773805237, α(Q³)≥84, α(Q⁴)≥441, δ₂=0.2283533875.
- **OPEN:** Θ(Q)=θ(Q); theta-tightness; θ(G′) SDP; fractional Haemers; new multiplicative functional; theta-rate family. No finite-only Θ claim.
