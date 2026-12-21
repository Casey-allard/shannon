# c7-l-w1 — Phase 7: symmetric completion attempt (partial, wrapped)

**Task task-86, Pod L.** Target: continue exhaustive `Aut(Q)`-orbit enumeration
of size-22 row-fibre patterns `m in {0,1,2}^49`, `sum=22`, clique constraints,
`m_0=1`, refining `alpha(Q^2) in {21,22}`. All results finite.

## Status: PARTIAL — stopped at lead request (CPU contention)

```
21 <= alpha(Q^2) <= 22     (exact still open in {21,22})
```

No new phase-7 orbit was found; no SAT lift / 22-set; **MILP never returned
status 2 (infeasible)**. Enumeration is therefore still **NOT complete**.
Rigorous bounds are unchanged; `alpha(Q^2)<=21` is NOT proved.

### What was done in phase 7

* Loaded all **90** distinct known orbits from lead
  `known_union_all.json`; rebuilt cuts for all `m_0=1` images under the full
  `Aut(Q)` group (order 294): **10,646** exact-assignment cuts. Verified all
  reps valid/m0=1 (normalizing if needed) and 90 unique canonical orbits.
* Ran resumable MILP (`scripts/resume_enum_p7.py`) with random objectives
  (`mip_rel_gap` huge to accept feasible incumbents) and periodic zero
  objective. Every trial returned **HiGHS status 13 = kTimeLimit** with
  **`res.x is None`** (no incumbent found), even at 30–90 s limits under
  load average ~180–230. No new orbit and no status-2 certificate.
* Optimized cuts to sparse equivalent form `sum_{j: y*_j=1} y_j <= 21`
  (only 22 nonzeros vs 98; valid under fixed weight `sum y=22`); no change in
  outcome (timeouts).
* LP relaxation with all 90 orbit cuts (`scripts/lp_with_cuts.py`): optimal
  objective **24.1538461538**, status0, so LP alone does not decide; no
  integer certificate.
* Tried a direct C++ DFS over raw patterns (`scripts/dfs_fast.cpp`): ~10M
  nodes/s but >34.6M nodes without reaching a solution; not used for claims.
* Audit: all known 90 orbits' lifts were UNSAT in prior phases; w5's 171
  unique pattern tests all UNSAT; our phase-6/7 CSP unchanged. No 22-set.

### Files

* `scripts/resume_enum_p7.py` (main resumable MILP), `lp_with_cuts.py`,
  `dfs_fast.cpp`, `qh_common.py`, `csp_general.py`, `qh_max_cliques.json`.
* `outputs/state_p7.json` (final partial state), `log_p7.txt`,
  `stdout_p7*.txt`, `lp_with_cuts.txt/.json`.
* Cleanup: all binaries (`dfs_fast.bin`, etc.), large edge lists and scratch
  outputs deleted; no running processes.

### Next step (for lead)

Lead is running a symmetry-broken `Stab_Aut(Q)(0)` lex-leader MILP alone to
attempt status-2 infeasibility proof. If it returns genuine HiGHS status 2
with cuts for all discovered orbits and all lifts UNSAT, then
`alpha(Q^2)<=21`, and with the verified 21-set `alpha(Q^2)=21`. Our resumable
state/log are saved for continuation. Otherwise the interval stays [21,22].
