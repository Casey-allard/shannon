# c7-l-w3 — Phase 7: continuation from the 90-orbit canonical union — PARTIAL (all MILPs time out / stopped by lead coordination)

Worker `c7-l-w3` (Pod L, task-86), Phase 7. Target: continue `Aut(Q)`-orbit
enumeration of size-22 row-fibre integer solutions `m` from the lead's
canonical union of all accessible sources (`known_union_all.json`,
`runs/phase7/pod_l_lower/members/c7-pod-l/outputs`, **90 distinct orbits**:
73 of size294, 16 of size147, 1 of size98); add full `u0=1` orbit cuts,
lift-test each new orbit, and run until genuine HiGHS status2 infeasible
(=> `alpha(Q^2)<=21`) or a SAT lift (=> verified 22-set).

## Final honest status (partial only)

* **Canonical union loaded: 90 orbits** (verified count 90; canonical dedup).
* **Independent lift test of all 90 known orbits:** all **UNSAT**
  (w4 phase-5 MAC helper `pa.lift_feasible`; max search nodes **153**; no
  node-limit hit; elapsed 53.1 s).
* **Full-orbit cuts built:** `10691` cuts over all `u0=1` images (same count
  as w4/lead). Model also includes 1379 maximal-clique rows, 49 `w<=u` rows,
  sum-equality row 98 vars, bound `u0=1`.
* **No new Phase-7 orbits were found.** All Phase-7 MILP attempts ended in
  timeouts with no valid primal (or were stopped for lead CPU coordination):
  - highspy incremental, zero objective, `time_limit=30`: `kTimeLimit`, no
    primal (`resume_from90_log.txt`, 85.8 s incl. lift tests).
  - highspy incremental, zero objective, `time_limit=600`: ran ~120 s,
    stopped per lead coordination; no primal, no infeasibility proof
    (`resume_long_highs_log.txt`).
  - highspy incremental random objectives: `kTimeLimit`, no valid primal
    (`resume_random_highs_log.txt`; a zero-array placeholder from `getSolution`
    was rejected as invalid and no state saved).
  - scipy MILP random normal objectives, `time_limit=45`: trials 1–2 status1,
    `hasx False` (`resume_scipy_random_log.txt`).
  - scipy MILP sparse integer random objectives, `time_limit=60`: trial1
    status1, `hasx False` (`resume_scipy_int_log.txt`).
* **`completed:false` — NEVER a genuine status2 infeasible; no SAT lift; no
  `M22_FOUND`.** Therefore this is **not** a proof of `alpha(Q^2)<=21`; the
  rigorous interval remains **`21 <= alpha(Q^2) <= 22`**
  (`alpha(G') in [20,21]`). No 22-set was found.

## Files (phase7 member dir)

* `scripts/resume_from90.py` — highspy incremental model seeded from the
  90-union; built 10691 cuts; lift-tested all 90 known (all False, max nodes
  153); zero-objective run returned `kTimeLimit` no primal.
* `scripts/resume_long_highs.py` — same model with `time_limit=600`; log
  `outputs/resume_long_highs_log.txt` (B&B reached nodes ~2114, no primal;
  killed for CPU coordination).
* `scripts/resume_random_highs.py` — random-objective highspy attempt
  (timeouts; zero-array rejected).
* `scripts/resume_scipy_random.py`, `scripts/resume_scipy_int.py` —
  scipy MILP random-objective attempts (timeouts, no primal).
* `scripts/dfs_ref.cpp` — copy of w1 DFS reference source (not compiled left);
  `outputs/max_cliques_for_dfs.txt` — maximal cliques file for possible C++
  DFS continuation. No binary remains.
* `outputs/phase7_final.json` (authoritative partial summary),
  `outputs/final.json` (corrected `completed:false`,
  `final_status=HighsModelStatus.kTimeLimit`), `outputs/progress.json`
  (90 reps + known lift records), and the `resume_*_log.txt` logs.
* `submission.json`.

**Not claimed:** exhaustive enumeration, `alpha(Q^2)<=21`, `alpha(Q^2)=21`,
or any Theta/Θ(C7) value. Lead is continuing with a symmetry-broken MILP
alone.
