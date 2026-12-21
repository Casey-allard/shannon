# c7-l-w4 — Phase 6: independent size-22 orbit enumeration (partial; final wrap)

**Worker:** `c7-l-w4` (Pod L, task `task-79`). **FINAL STATUS: partial, not exhaustive.**

```
21 <= alpha(Q^2) <= 22,      20 <= alpha(G') <= 21.   Exact value OPEN in {21,22}.
```

- Our independent enumerator reached **known_orbits = 90** distinct Aut(Q)-orbits
  (**84 initial distinct accessible orbits + 6 newly discovered orbits 85–90**),
  **cuts = 10691**, after adding full 294-image no-good cuts for every orbit.
- It was stopped at the lead deadline while MILP was still feasible/finding or
  proving (elapsed 137.1 s at saved orbit 90). **It did NOT return infeasibility
  / status2**, so this is **NOT a proof of alpha(Q²)≤21**.
- All six newly found orbit lifts were tested independently by our
  expanded-domain AC-3/MAC: **UNSAT** (`[False,23]`, all). Every previously known
  pattern/orbit lift was also UNSAT in independent audits; **no 22-set found**.
- w1's final cross-source canonical union file (`final_union_orbits.json`)
  reports **88** accessible distinct orbits at wrap (our internal MILP known set
  reached 90; both files are partial and contain no completion claim).
- No 22-set candidate exists in any worker output.

## Files

- `scripts/01_complete_enum.py` — independent nested-binary `(u,w)` MILP
  enumerator seeded with 79 known orbits (w3/w1/w5), full 294-image exact
  no-good cuts, independent lift tests. Found orbits 80–81 before budget.
- `scripts/03_full_known_test.py` — resumable incremental HiGHS enumerator
  seeded with ALL known orbits from w3/w1/w5/lead (84 at start; picks up
  `full_known_status.json`). Final saved run: known 90, cuts 10691.
- `scripts/02_phase6_audit.py` — dynamic source counts/union/validity and
  21-set lower audit.
- `scripts/02_dfs_enum.cpp` — independent C++ DFS enumerator source (tested
  only; not completed; compiled binary deleted).
- `outputs/full_known_status.json` — final saved enumerator state
  (`completed:false`, `new_orbits` six, all lifts false, cuts10691,
  elapsed137.1s; no infeasibility status).
- `outputs/phase6_audit.json/.txt`, `outputs/enum_progress.json`, logs,
  `outputs/SHA256SUMS.txt`.
- `scratch/` empty; no binaries anywhere.

## Formulation and audit

For sum 22, `m_x≤2` (max sum with m0≥3 is19<22; m0≥4 is16<22; by
vertex-transitivity no m_x≥3). Nested binary `u_x=1[m_x≥1]`,
`w_x=1[m_x≥2]`, `w≤u`, `m=u+w`; `sum m=22`; `sum_{x∈C}m_x≤4` for all 1379
maximal cliques of Q; `u0=1` valid by translation; exact-assignment no-good
cuts over all 294 Aut(Q) orbit images with image-u0=1. Lifts: m=1 rows map to
49 vertices, m=2 rows to 539 unordered T-edge pairs; all cross pairs of
adjacent rows must be T-adjacent; same-row twins T-adjacent; exhaustive
AC-3/MAC with one single-row image fixed to 0. All formulations independently
reviewed; no error found.

## Known-orbit counts / audit

- w3 phase-5: 67 reps, partial (`completed=false`); w1 phase-5 independent:
  44; union 75. w5 extra patterns: 22 binary, 4 new beyond union75 → 79.
- Phase-6 new: lead 2, w1 resume up to 11 (stopped by deadline; w1 reported
  known_total_our_milp86, cross-source accessible union88), w3 resume stopped
  by HiGHS time limit at76, our enumerators new orbits 80,81 then 85–90.
- Every checked orbit is valid (`sum22`, `m∈{0,1,2}`, clique-feasible) and
  every checked lift is UNSAT; w5 phase-6 CSP tested all 145 supplied
  patterns UNSAT; lower21 (21 vertices, 210 pairs, 0 conflicts) re-verified.
- w2 phase6 consolidation bounds are consistent; no new strict bound.
- No false alpha=21/completion claim found; only partial coverage.

## Outcome rule

Because MILP did **not** reach infeasibility/status2, exact alpha(Q²) stays
**open in {21,22}**. If resumed, run `scripts/03_full_known_test.py` (it
reloads saved new orbits) until HiGHS returns infeasible after excluding every
orbit and all new lifts are UNSAT; then alpha(Q²)=21 would be certified.
