# Pod L — PHASE 5 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-73` (`solve-p5-l`).
**Phase-5 dir:** `runs/phase5/pod_l_lower/`.
**Full report:** `PHASE5_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

Corridor unchanged (`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`).
**Rigorous `α(Q²)` interval unchanged: `21 ≤ α(Q²) ≤ 22`**
(`α(G′)∈[20,21]`); exact open in `{21,22}`. No 22-set found and **no proof
of `α≤21`**: exhaustive enumeration of size-22 row-fibre patterns was
**partial**, with **75 distinct `Aut(Q)`-orbits all lift-UNSAT**.
Theta-tightness/H3 remains open; no finite-only Θ claim.

## Key Phase-5 results

1. **Pattern reduction:** any 22-code has row counts `m_x∈{0,1,2}` with at
   least one1 (WLOG `m_0=1`); `m_x≥3` impossible at sum22 by transitivity
   (`m_0≥3` max19; `m_0≥4` max16); all-`{0,2}` patterns infeasible.
2. **Lift model:** `m=u+w`, `u=[m≥1]`, `w=[m≥2]`, `w≤u`, `Σm=22`; lift is
   a graph homomorphism `H_m→complement(Q)` (row twins adjacent; adjacent
   rows all cross adjacent; target edges =22 allowed nonedge differences).
3. **Partial exhaustive orbit enumeration:** w3 enumerated **67 distinct
   `Aut(Q)`-orbits** of size-22 `m∈{0,1,2}` (61 binary; 6 with `m_x=2`:
   3 with one2, 2 with three2s, 1 with two2s) with full-orbit no-good cuts;
   **all 67 lifts UNSAT**, exhaustive AC+MRV, max nodes27,953 (no limit
   hit), `completed=false` (MILP still feasible when wrapped).
   w1 independently enumerated **44 orbits**; canonical intersection36,
   **union75 distinct orbits**, all UNSAT; w1 audited **all67 w3 orbits**
   UNSAT (66 in23–41 nodes, one hard ~32.8k). w4 audited formulation
   sound/complete conditional on completion and retested36 reps UNSAT.
   w5 tested 12 removal orbits +22 extra random binary orbits +11 patterns
   with `m_x≥2` (all no lift, heuristic).
4. **Not only removals of size-23 supports:** lead proved all23 deletions
   of the representative size-23 support are UNSAT, but found a non-extendable
   clique-feasible size-22 binary support
   `[0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47]` with hom
   UNSAT. Phase-4's 12 removal orbits are only a subclass; 61 binary orbits
   in w3's partial list show the broader space.
5. **No 22-set found; no `M22_FOUND` in any output.** If `α=22`, product
   rate `√22=4.690415760`; if21, `√21=4.582575695`; both `<θ(Q)=5.216754753`.
6. **Theta-tightness (w2):** no new multiplicative upper bound below
   `θ(Q)=5.216754752740535`; θ=θ′=Delsarte LP; fractional Haemers
   `√21≤Θ(Q)≤H_f≤6.125`, no `d/s<5.21675`; `θ(G′)∈[20,27.21453]` unsolved.
   **H3 conditional (open):** `ρ₂(G⊠H)≤Cρ₂(G)ρ₂(H)` with
   `C<θ(Q)/4=1.3041887` ⇒ `Θ(Q)≤F₂(Q)≤4C≤5<θ(Q)` (refutes equality route
   for Q, not C7 upper); `C=1` false, `C≥5/4` forced, observed sup ratio1.25.
   One-way conditional `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`; converse not established.

## Deliverables (all present)

Root: `PHASE5_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`. Members `members/c7-pod-l`, `c7-l-w1`…`c7-l-w5`: each
`README.md`, `submission.json`, `scripts/`, `outputs/`. No binaries,
pycache, or scratch files remain.

## Status

Phase 5 complete per lead deadline. **Open:** exact `α(Q²)∈{21,22}`
(resume exhaustive size-22 orbit enumeration: 67 w3 orbits done, remaining
unclassified; all75 distinct tested orbits UNSAT so far); theta-tightness;
H3; `θ(G′)` SDP; fractional Haemers; theta-rate family. No finite-only Θ
claim; prior retractions retained.
