# c7-l-w1 — Phase 5: size-22 row-fibre patterns, orbits, and lift audit

**Task task-73, Pod L.** Target: decide `alpha(Q^2)=21 or 22` via size-22
row-fibre patterns `m_x=|S_x|` sum22, clique constraints
`sum_{x in C} m_x<=4` for all 1379 maximal cliques of Q, plus lift
realizability (`H_m -> complement(Q)`). All finite.

## Final rigorous status

```
21 <= alpha(Q^2) <= 22    (exact value open in {21,22})
```

No 22-set was found. Enumeration was **NOT completed** at wrap-up; no proof
of `alpha<=21` was obtained. Certified work is partial orbit coverage only.

## Structural facts verified

* **Pattern space is m_x in {0,1,2} with at least one 1.** MILP: for every one
  of the 49 vertices x, no size-22 row-fibre pattern has `m_x>=3`
  (49/49 infeasible); all-`{0,2}` patterns (m=2v, sum v=11) are infeasible.
  Hence every size-22 pattern has some `m_x=1`; translating that vertex to 0
  gives `m_0=1` wlog, so the `{0,1,2}`, `m_0=1` enumeration class is
  exhaustive for patterns.
* **Pattern space is large.** 25 random MILP optima gave at least 15
  distinct `Aut(Q)`-orbits (`outputs/sample_orbits22.json`).

## Independent orbit enumeration (incomplete at wrap-up)

Our MILP scheme (`scripts/enum_orbits_m012.py`): binary `q_i=[m_i>=1]`,
`r_i=[m_i>=2]`, `m=q+r`; clique constraints, `sum=22`, `q_0=1,r_0=0`;
no-good cuts exclude full `Aut(Q)`-orbit images with `m_0=1`. After fixing
an early sign bug (`r-q<=0` row), it ran fast and logged **44 distinct
`Aut(Q)`-orbits** before the wrap-up stop (`outputs/enum_orbits_m012.txt`,
`outputs/size22_orbits_m012.json`). It did not reach infeasibility; the log
does not prove completeness.

Parallel `w3` log at wrap-up has **67 distinct orbits**; cross-check with our
canonicalisation: intersection **36**, union **75** distinct orbits
(`outputs/compare_orbits.json`). w3's enumeration is also incomplete (cap
5000, 67 logged).

## Independent lift audit (fast CSP)

`scripts/csp_general.py` builds `H_m` (22 copies; edges when same row or
Q-adjacent rows) and runs 49-bit-domain AC-3 + MRV backtracking to test
`H_m -> complement(Q)`; for SAT it reconstructs 22 points and verifies them
pairwise in `Q^2`.

* **All 67 w3 orbits independently audited UNSAT** by our solver
  (`outputs/audit_w3_orbits.json`; 66/67 need 23–41 nodes, one hard orbit
  needed ~32759/27953 nodes); all lifts False.
* **All 8 orbits found only by us** (44 minus intersection36) tested UNSAT;
  `scripts/audit_ours.py` tested 20 orbits including overlap, all UNSAT
  (`outputs/audit_ours_extras.json`). Therefore **75 distinct orbits have
  been tested, all lifts False**, but this is a partial cover, not all.
* Earlier random tests: lead binary support → UNSAT 24 nodes/1.0s; our
  binary support → UNSAT 23 nodes/0.44s; 11 random patterns (including
  `m_x=2` cases) → all UNSAT 23–101 nodes; 4 forced `m_x>=2` patterns →
  UNSAT 23 nodes (`outputs/test_more22.txt`, `outputs/test_supports22.txt`,
  `outputs/sample_patterns22.txt`).

## Other searches

* 2D-fibre LP (140301 rows, 2055256 nnz): did not complete in 240s; no value
  claimed (`outputs/fibre2_lp_q2.txt`).
* C++ ILS (4 seeds from verified 21-set): stopped at wall timeout without
  improving total21; no 22-set found (`outputs/q2_ils_s11..14.json/.log`).
* Row-fibre relaxation (Phase 4): LP24.5, integer max23; size23 ruled out.

## Files & cleanup

* Scripts: `qh_common.py`, `csp_fast.py`, `csp_general.py`,
  `probe_size22.py`, `sample_patterns22.py`, `test_supports22.py`,
  `test_more22.py`, `sample_orbits22.py`, `enum_orbits_m012.py`,
  `audit_w3_orbits.py`, `audit_w3_new.py`, `audit_ours.py`,
  `compare_orbits.py`, `export_q2_graph.py`, `fibre2_lp_q2.py`,
  `ils_q2.cpp`.
* Outputs: as linked above plus `phase5_status.json`.
* **Cleanup:** all compiled binaries, edge-list intermediates, and pycache
  deleted; no running processes.

## Bottom line

Rigorous interval remains **21<=alpha(Q^2)<=22**. 75 distinct size-22
`Aut(Q)`-orbits (w3 67, ours 44, overlap36) have been enumerated/audited
with all lifts UNSAT, but enumeration is incomplete, so `alpha=21` is NOT
proved. Finishing requires exhaustive orbit enumeration (or a new upper
bound) and testing the remaining orbits; otherwise find a 22-set.
