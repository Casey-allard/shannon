# Pod L — PHASE 8 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-90` (`solve-p8-l`).
**Phase-8 dir:** `runs/phase8/pod_l_lower/`.
**Full report:** `PHASE8_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**Rigorous `α(Q²)` interval unchanged `21 ≤ α(Q²) ≤ 22`** (`α(G′)∈[20,21]`);
**exact open in `{21,22}`**. No new orbit; no22-set; no full exhaustion
certificate. Theta-tightness open; H3 route dead for all constants;
universal finite H3 open; no finite-only Θ claim.

## New exact Phase-8 result (histogram decomposition)

Write `a=#rows with m_x=2`. Known90 orbits: **a=0:84, a=1:3, a=2:1, a=3:2**;
none a≥4. For a≥1 translate a doubled row to0 and fix `W={m=2}` up to
`Stab_Aut(Q)(0)` (order6); reduce to49 binary `u=[m≥1]`, Σu=22-a, clique
rows `Σ_{i∈C}u_i≤4-|W∩C|`, sparse no-good cuts on known same-a u-supports.
Results:
- **a=1:** 1 W rep,15 cuts → kInfeasible (6.2s).
- **a=2:** 10 W reps → all10 kInfeasible.
- **a=3:** 198 W reps → all198 kInfeasible (10.8s total).
⇒ **no unknown size-22 row-fibre orbit with a=1,2,3.**

Remaining open:
- **a=0 binary:**84 known binary orbits;49-var MILP,1379 clique rows,
  10,142 sparse cuts → HiGHS kTimeLimit55s no x/no infeasibility.
- **a≥4:**0 known; max|W| with |W∩C|≤2 is10; fixed-histogram SA a4..11
  found no penalty0 (bestP a4:2,a5:3,a6:3,a7:4,a9:5,a10:5; a8 poor mixing);
  no proof infeasible.

## Other searches (all negative)

- Lead global SA >10.2M steps: zero-penalty states all known raw images
  (18,744 checked);0 new.
- w5:914 chains,2.24M steps, penalty0 only known,0 new;5 MILP samples all
  known and exhaustive lift-UNSAT.
- w3: verified23912 raw patterns = known90 images, all valid; custom
  ternary/binary B&B did not finish; no new pattern/no exhaustion proof.
- w1/w4: long highspy/branch runs kTimeLimit, no status2, no new orbit.
- w2: theta/H3 consolidation.

## Theta/H3

θ(Q)=5.216754752740535; θ(Q²)=27.214530150240957; θ(G′)∈[20,27.21453015]
unsolved; θ=θ′=Delsarte LP; fractional Haemers √21≤Θ(Q)≤H_f≤6.125 no
d/s<5.21675; G_p best explicit Q6.398402. H3 route dead for every C:
U1=4.0628815876,U2=4.0122175913 ⇒ C≥21/U2²=1.304518790972>θ(Q)/4 and
Cρ₂(Q)≥21/U2=5.234013241329>θ(Q); universal finite H3 open.
Rates: α21→√21=4.582575695,lift1029 rate3.1773805237,α(Q³)≥84,α(Q⁴)≥441,
δ₂=0.2283533875; α22→√22=4.690415760,lift1078 rate3.2021115724,α(Q³)≥88,
α(Q⁴)≥484,δ₂=0.1916083108. One-way `Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not
established.

## Deliverables

Root: `PHASE8_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`; members `c7-pod-l`,`c7-l-w1`…`w5`: README, submission,
scripts, outputs. No binaries/pycache/scratch.

## Status

Phase8 complete at lead deadline. **Proved:** no unknown a=1,2,3 orbits;
known raw count23912 valid. **Open:** a=0 binary (timeout), a≥4 (unproved),
theta-tightness/H3. Rigorous `21≤α(Q²)≤22`; exact open; no22-set; no proof
α≤21; no finite-only Θ claim.
