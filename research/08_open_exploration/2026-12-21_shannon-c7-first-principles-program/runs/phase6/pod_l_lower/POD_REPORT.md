# Pod L — PHASE 6 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-79` (`solve-p6-l`).
**Phase-6 dir:** `runs/phase6/pod_l_lower/`.
**Full report:** `PHASE6_RESULTS.md`; blockers: `BLOCKER.md`; ledger:
`LEDGER.md`; roster: `ROSTER.json`; machine report: `POD_REPORT.json`.

## Executive verdict

Corridor unchanged (`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`).
**Rigorous `α(Q²)` interval unchanged: `21 ≤ α(Q²) ≤ 22`** (`α(G′)∈[20,21]`).
**Exact `α(Q²)∈{21,22}` is OPEN.** No 22-set found; **no proof of
`α(Q²)≤21`**: the resumed exhaustive `Aut(Q)`-orbit enumeration did **not**
reach MILP infeasibility/status2. At the lead-deadline wrap the canonical
cross-source union is **88 distinct size-22 orbits, all lifts UNSAT**
(partial coverage only). Theta-tightness/H3 open; no finite-only Θ claim.

## Resumed enumeration at wrap

- Phase-5 canonical known set: **75 distinct `Aut(Q)`-orbits** (w3 67 +
  w1 44, intersection36; orbit sizes 294×63,147×11,98×1; 20,237 images).
- **w1:** resumed MILP seeded75 (8,996 cuts), full-`Aut(Q)` cuts for all
  `m0=1` images; found **11 new orbits** (labels76..86), all lift UNSAT
  (fast AC-3+MRV, 23 nodes). Last MILP status0/orbit86; next interrupted.
  Canonical cross-source union `final_union_orbits.json` = **88 distinct
  orbits**, all UNSAT (w3p5 67,w1p5 44,w3p6all76,w4p6new6,w1p6new11,
  leadp6 2,leadlast1).
- **w4:** independent highspy run seeded84 canonical; reached its own
  `known_orbits=90`, cuts10,691, new6, elapsed137 s; all lifts UNSAT;
  `completed=false`; incomplete. (Own accounting vs canonical union88.)
- **w3:** found orbit76 UNSAT then 120 s HiGHS timeout; earlier
  `completed:true` was WRONG (timeout status1 misclassified by
  `completed:(status!=0 or x is None)`), flagged by Pod V; **retracted and
  corrected** to `completed=false`, `last_status=3`; only76 partial. Its
  `test_remaining_log` proves a further valid orbit beyond76.
- **w5:** collected **145 unique feasible patterns**, exhaustive AC+MRV lift
  CSP all UNSAT (43,793 nodes, max40,097,10.3 s); not canonical complete
  enumeration; partial only.
- **Lead:** built canonical `known_orbits75.json`; resumed MILP cuts all75
  (20,237 rows); fixed `w−u` sign bug; found new orbits (leadp6 2 +
  leadlast1) all UNSAT; C++ DFS prototypes unfinished (not used; binaries
  deleted).
- **No MILP run reached status2 infeasible; no SAT lift; no 22-set.**
  Coverage partial; `α≤21` NOT proved; rigorous `[21,22]` unchanged.

## Theta-tightness / H3 (w2, corrected)

No new multiplicative upper below `θ(Q)=5.216754752740535`; θ=θ′=Delsarte
LP; `θ(G′)∈[20,27.21453]` unsolved; fractional Haemers
`√21≤Θ(Q)≤H_f≤6.125`, no `d/s<5.21675`.
**Corrected H3 (Phase5 synthesis/Pod S; open):** `ρ₂(Q)≤4.0065661` is
numerical SDP residual, not exact PSD. Exact disjunction:
`ρ₂(Q)≥4.0987803` OR H3 with `C≤5/4` fails. Universal `C≥5/4`; if
`ρ₂(Q)=4` then `C≥21/16=1.3125`; numeric `C≥1.30820158`; size-dependent
bound proved. H3 `C≤5/4` ⇒ `F₂(Q)≤5.123475375<θ(Q)` (refutes Q equality
route only, not C7 upper); `C<θ(Q)/4.0987803=1.2727578379` suffices.

Rates: α=21 →√21=4.582575695, lift1029 rate3.1773805237, α(Q³)≥84,
α(Q⁴)≥441, δ₂=0.2283533875; α=22 →√22=4.690415760, lift1078 rate3.2021115724,
α(Q³)≥88, α(Q⁴)≥484, δ₂=0.1916083108 (finite only). One-way conditional
`Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7)`; converse not established.

## Deliverables

Root: `PHASE6_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`. Members `members/c7-pod-l`, `c7-l-w1`…`c7-l-w5`:
README, submission, scripts, outputs. No binaries/pycache/scratch.

## Status

Phase 6 complete at lead deadline. **Open:** exact `α(Q²)∈{21,22}` (finish
orbit enumeration to genuine status2 infeasibility or SAT lift); theta-
tightness; H3; `θ(G′)`; fractional Haemers; theta-rate family. No
finite-only Θ claim; w3 retraction preserved.
