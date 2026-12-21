# c7-l-w1 — Phase 8: HiGHS proof attempt with 90 orbit cuts (partial, wrapped)

**Task task-90, Pod L.** Target: obtain a genuine exact infeasibility
certificate for the 90-orbit size-22 row-fibre model, or new orbit/SAT lift.
All finite; no `Theta` claim.

## Final status: PARTIAL (stopped by lead deadline)

```
21 <= alpha(Q^2) <= 22    (exact still open in {21,22})
```

**No HiGHS status2/Infeasible certificate was obtained. No new orbit; no
22-set/lift SAT.** Rigorous bounds unchanged; enumeration remains incomplete
in the certificate sense (all known90 orbits lift-UNSAT, no new orbit found).

### What was run

* Loaded `known_union_all.json` (90 unique `Aut(Q)`-orbits). Built model with
  98 binary variables `q_i=[m_i>=1]`, `r_i=[m_i>=2]`, clique constraints,
  `sum=22`, `m_0=1`, and exact-assignment orbit cuts in sparse form
  `sum_{ones y*_j=1} y_j <=21` (valid because total y weight=22).
  Direct HiGHS added cuts for all `m0=1` images; duplicate images from smaller
  orbits gave 11748 rows (logical unique set 10646); duplicates are identical
  and do not change feasibility.
* **HiGHS direct (8 threads, presolve on, symmetry detection on, heuristics
  effort 0, objective 0), 180 s limit**: `HighsModelStatus.kTimeLimit`,
  3590 nodes, no incumbent, dual bound 0; no certificate
  (`outputs/p8_highs_log.txt`, `outputs/p8_highs_result.json`).
* **Second longer run (600 s limit)**: stopped at lead deadline after
  **228.8 s wall, 10,689 nodes, 54.53% B&B explored**, still `BestSol=inf`,
  BestBound=0, no status2; log saved `outputs/p8_highs_log600.txt`. No
  certificate is claimed.
* Earlier LP with all90 cuts had optimum 24.1538461538, so LP alone does not
  decide.
* All known90 lifts were already UNSAT; w5 tested 171 unique patterns all
  UNSAT. No SAT lift/22-set anywhere.

### Files

* `scripts/p8_highs_proof.py`, `qh_common.py`, `csp_general.py`;
  `outputs/qh_max_cliques.json`.
* `outputs/p8_highs_log.txt` (180 s run), `outputs/p8_highs_log600.txt`
  (long run stopped at deadline), `outputs/p8_highs_result.json` (180 s
  status), `outputs/p8_state.json` (final partial state).
* Cleanup: no binaries/scratch; no running processes.

### To finish

Resume a single long zero-objective HiGHS run (symmetry detection found 2
generators; 8 threads) from scratch under free CPU; at ~54.5% in229 s it
needs roughly double time (~400-450 s under current load) to complete the
B&B tree and hopefully return genuine status2 `Infeasible`. If status2 is
returned with cuts for all discovered orbits and all lifts UNSAT, then
`alpha(Q^2)<=21`; combined with the verified 21-set, `alpha(Q^2)=21`.
