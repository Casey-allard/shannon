# Pod L — PHASE 6 BLOCKER: α(Q²)∈{21,22} — orbit enumeration incomplete; theta-tightness open

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-79`.
**Status:** rigorous **`21 ≤ α(Q²) ≤ 22`** unchanged (`α(G′)∈[20,21]`);
exact open `{21,22}`. Resumed exhaustive orbit enumeration of size-22
row-fibre patterns reached canonical union **88 distinct orbits, all lifts
UNSAT**, but **no MILP infeasibility was reached**; enumeration incomplete.
No 22-set; **no proof α≤21**. No finite-only Θ claim.

## 1. Remaining lemma(s)

> **Q★-finite.** Decide `α(Q²)∈{21,22}`. Resume MILP orbit enumeration
> (`m∈{0,1,2}`, `Σm=22`, 1379 clique inequalities, WLOG `m0=1`, no-good cuts
> over all `Aut(Q)` images) from saved state/cuts at 88 canonical orbits;
> run to HiGHS status2 infeasible with all lifts UNSAT ⇒ α≤21, or find SAT
> lift ⇒ verified22-set ⇒ α=22.

> **Q★-asymptotic.** Decide `Θ(Q)=θ(Q)=5.216754752740535`; positive ⇒
> `Θ(C7)=θ(C7)` (one-way); negative via H3 or another multiplicative upper.

> **H3.** `ρ₂(G⊠H)≤C ρ₂(G)ρ₂(H)`; exact Phase-5 disjunction:
> `ρ₂(Q)≥4.0987803` OR H3 with `C≤5/4` fails; universal `C≥5/4`; if
> `ρ₂(Q)=4` then `C≥21/16=1.3125`; numeric `C≥1.30820158`; size-dependent
> bound proved; universal finite H3 open. H3 `C≤5/4` ⇒
> `F₂(Q)≤5.123475375<θ(Q)` (refutes Q equality route only, not C7 upper).

## 2. Established / retractions

| id | statement | evidence |
|---|---|---|
| P5/P6 | size-22 row counts `m_x∈{0,1,2}`, some1, WLOG `m0=1`; lift `H_m→complement(Q)`; 1379 maximal cliques; 75 known phase5 orbits all UNSAT | Phase5; lead `known_orbits75.json` |
| P6-1 | w1 resumed MILP +11 new orbits (labels76..86), all lift UNSAT (23 nodes); last status0 orbit86, next interrupted | w1 `resume_state.json`, `resume_log.txt` |
| P6-2 | w4 independent partial: own known_orbits90/cuts10691/new6, all lifts UNSAT, completed=false | w4 `full_known_status.json` |
| P6-3 | w3 partial76; **completed:true retracted** (timeout status1 misread); corrected completed=false,last_status3; test_remaining shows further valid orbit | w3 `m22_resume_final.json`; PodV |
| P6-4 | w5 145 collected patterns exhaustive CSP all UNSAT (43,793 nodes) — exhaustive for set, not canonical orbit exhaustive | w5 `exhaustive_csp.json` |
| P6-5 | canonical cross-source union at wrap **88 distinct orbits**, all lifts UNSAT; **partial only, MILP never infeasible** | w1 `final_union_orbits.json` |
| P6-6 | lead resumed MILP cuts all75 (20,237 rows), fixed w−u sign bug, found new orbits (leadp6 2 + leadlast1) all UNSAT; C++ DFS prototypes not finished/not used | lead outputs/scripts |
| P6-7 | theta: θ(Q)=5.216754753; θ(G′)∈[20,27.21453] unsolved; θ=θ′=Delsarte LP; fractional Haemers `√21≤Θ(Q)≤H_f≤6.125`, no d/s<5.21675; no new strict multiplicative upper<θ(Q) | w2 `phase6_audit.json` |
| P6-8 | rates finite: α21→√21=4.582575695,1029-word lift rate3.1773805237,α(Q³)≥84,α(Q⁴)≥441,δ₂=0.2283533875; α22→√22=4.690415760,1078-word rate3.2021115724,α(Q³)≥88,α(Q⁴)≥484,δ₂=0.1916083108 | w2/w1 |
| P6-9 | one-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established | Phase3–6 |

## 3. Blockers / next steps

1. **Complete orbit enumeration** with genuine HiGHS status2 infeasible
   (not timeout); at wrap canonical union88 all UNSAT, still finding new
   orbits when stopped. Use w1/w4 saved state/cuts; verify completion status
   correctly; any SAT lift → verify 22-set (231 pairs zero conflicts).
2. **Theta-tightness:** H3, fractional Haemers, `θ(G′)` 27-block SDP, new
   multiplicative functional; theta-rate family.
3. **Uniform defect/umbrella gap** analytic obligation.
4. **Caveat:** finite `α(Q²)≤22<27.2145=θ(Q²)` not asymptotic.

**Bottom line.** Phase 6 resumed from75 to canonical union88 orbits all lifts
UNSAT but did not finish; rigorous `21≤α(Q²)≤22`; exact open; theta-tightness
open; no finite-only Θ claim. w3 `completed:true` retracted; no invalid value
cited.
