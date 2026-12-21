# c7-l-w1 — Phase 6: resumed exhaustive orbit enumeration of size-22 patterns

**Task task-79, Pod L.** Target: finish exhaustive `Aut(Q)`-orbit enumeration
of size-22 row-fibre patterns `m in {0,1,2}^49`, `sum m=22`, all clique
constraints, `m_0=1`, with lift tests; decide `alpha(Q^2)=21 or 22`.

## Final status (wrap-up per lead deadline)

```
21 <= alpha(Q^2) <= 22     (exact still open in {21,22})
```

**Enumeration is NOT complete. No infeasibility/status-2 certificate was
reached; no SAT lift / 22-set was found.** MILP was killed at the deadline
while searching for the next orbit. Rigorous bounds unchanged.

### Counts at wrap-up

* Our resumed MILP (`scripts/resume_enum_m22.py`): seeded with all **75**
  distinct known orbits (w3 Phase-5 67 + our Phase-5 44, union 75), added
  no-good cuts for all `m_0=1` images of each orbit (initial 8,996 cuts),
  and found **11 new orbits** (labels 76..86), all lift-UNSAT by our
  `csp_general.py` (23 nodes each; lift time 0.5–0.9 s). Our log therefore
  reaches **86 distinct orbits**; cuts 8,996+11*132 = **10,448**.
  It never reached MILP status 2/infeasible.
* Cross-source union from accessible files at wrap-up (w3 Phase-5 67,
  our Phase-5 44, w3 Phase-6 all 76, w4 Phase-6 new 6, our Phase-6 new 11,
  lead Phase-6 2+1): **88 distinct orbits** (`outputs/final_union_orbits.json`).
  Lead reports `known_total=91`; all known lifts are UNSAT.
* Last MILP result: status 0, found new orbit 86; next solve was interrupted
  by the lead deadline (no timeout status certificate). State saved in
  `outputs/resume_state.json`, log `outputs/resume_log.txt`.

### What was verified

* Pattern-space facts (Phase 5, re-used): no size-22 pattern has `m_x>=3`
  (all 49 MILPs infeasible); all-`{0,2}` patterns infeasible; hence
  `m in {0,1,2}` with some 1, and `m_0=1` wlog is exhaustive for the
  pattern space.
* Our resumed enumerator adds cuts for all `m_0=1` images under the full
  `Aut(Q)` group (order 294), so each new MILP solution is a new orbit.
* All 11 new orbits + previously audited 67 w3 orbits + all other known
  orbits had lift UNSAT (CSP `H_m -> complement(Q)`), no SAT.
* C++ DFS (`scripts/enum_m22_dfs.cpp`) was tested but did not finish within
  the short budget; not used for a claim.

## Files

* Scripts: `resume_enum_m22.py` (main resumed MILP with incremental saved
  state/log/lift tests), `qh_common.py`, `csp_general.py`, `enum_m22_dfs.cpp`
  (unfinished alternative DFS), `audit_w3_orbits.py`, `audit_w3_new.py`,
  `audit_ours.py`, `compare_orbits.py`, `export_q2_graph.py`.
* Outputs: `resume_log.txt`, `resume_state.json`, `resume_stdout.txt`,
  `final_union_orbits.json`, `audit_w3_orbits.json`, `audit_ours_extras.json`,
  `compare_orbits.json`, `enum_m22_dfs_test.txt`.
* Cleanup: all compiled binaries (`enum_m22_dfs.bin`, `ils_q2.bin`), scratch
  DFS outputs and large edge lists deleted; no pycache; no running processes.

## To finish

Resume `resume_enum_m22.py` from the saved state (all known orbits/cuts are
reconstructible from `resume_state.json` + Phase-5 logs) until MILP returns
status 2 (infeasible) — then `alpha(Q^2)<=21`, so with the verified 21-set
`alpha(Q^2)=21` — or until a SAT lift appears (verified 22-set, `alpha=22`).
Keep incremental state after every orbit. Current coverage is partial only.
