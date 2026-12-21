# c7-l-w4 — Phase 7: continuation from 90 size-22 orbits (partial; stopped at deadline)

**Worker:** `c7-l-w4` (Pod L, `task-86`). **Final status: PARTIAL / INCOMPLETE.**
Certified bounds remain **21 ≤ α(Q²) ≤ 22**, α(G′)∈[20,21]; exact value **open in {21,22}**.
No completion claim; HiGHS never returned infeasibility/status2.

## What was run

- Seeded from lead's canonical `known_union_all.json`: **90 distinct Aut(Q)-orbits**
  (orbit sizes 294×73, 147×16, 98×1).
- Built incremental highspy MILP over nested binary `(u,w)`:
  `u=1[m≥1]`, `w=1[m≥2]`, `w≤u`, `m=u+w`, sum 22, `u0=1`;
  1379 maximal-clique rows `sum_{x∈C}m_x≤4`;
  exact-assignment no-good cuts over **all 294 Aut(Q) images with u0=1** for every known orbit.
  Final model: **rows 12120, cuts 10691, 98 binary variables** (matches the raw-pattern
  count of the 90 known orbits with u0=1).
- Independent lift tester: pair-domain expanded AC-3/MAC from Phase 5
  (`m=1→49 vertices`, `m=2→539 T-edge pairs`, all cross pairs T-adjacent,
  same-row twins T-adjacent); all known90 lifts were already verified UNSAT
  (w3/w5 and our earlier tests).

## Observed outcome (partial)

- `scripts/01_resume_enum.py` first random-objective run: 25.0 s `kTimeLimit`,
  no feasible incumbent.
- Zero-objective feasibility run: 180.9 s `kTimeLimit`, no feasible incumbent
  (`iter 1 status HighsModelStatus.kTimeLimit no feasible incumbent yet; time 180.9`).
- Restarted zero-objective run with 600 s limit was killed at the lead deadline
  while still solving; no new orbit and no status2.
- Final saved state: `initial_known=90`, `final_known=90`, `new_count=0`,
  `cuts=10691`, `completed=false`, last status `kTimeLimit`.
  **No new orbit discovered in phase7 by this worker; no 22-set found.**
- Separate C++ CP/DFS attempted raw enumeration but was stopped (not completed);
  no certificate/count claimed. All scratch binaries deleted.

## Sibling audit (phase7 snapshot)

- **w1 phase7:** random objective run90.5s timeout, known90, no new orbits.
- **w3 phase7:** loaded90, cuts10691, ran85.8s, `kTimeLimit`, known90, new0;
  `final.json completed=false`; known lifts all false (max nodes153).
- **w5 phase7:** independent expanded CSP over171 collected/random patterns,
  all UNSAT (max45497 nodes, total335601, 23.7s); not exhaustive orbit coverage.
- **w2 phase7:** consolidation only; no new strict multiplicative bound;
  theta/rho2 U1/U2 bounds and alpha∈[21,22] valid.
- **Lead:** recomputed canonical union = exactly90 accessible orbits; is running
  symmetry-broken Stab0 lex-leader MILP to try an infeasibility proof.
- No worker phase7 claims completion; no false α=21 claim found.
- Lower21 remains verified from phase3 w1 witness (21 vertices, 210 pairs, 0 conflicts).

## Files

- `scripts/01_resume_enum.py` — incremental highspy enumerator (seeded90, full cuts).
- `scripts/02_dfs_enum.cpp` — C++ DFS source (not completed).
- `scripts/03_cp_enum.cpp` — dynamic CP/DFS count source (not completed; scratch binary deleted).
- `outputs/phase7_enum_final.json`, `outputs/phase7_enum_progress.json`,
  `outputs/01_run.log`, `outputs/highs.log`, `outputs/SHA256SUMS.txt`.
- `scratch/` empty; no binaries remain.

## Resume rule

Continuing requires an infeasibility proof (HiGHS status2 / completed=true) with all
discovered orbits covered and all lift tests UNSAT; **no such certificate exists here**.
Lead's symmetry-broken run may supply it. Until then exact α(Q²) remains open.
