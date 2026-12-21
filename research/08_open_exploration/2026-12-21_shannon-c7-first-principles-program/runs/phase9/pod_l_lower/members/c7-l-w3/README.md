# c7-l-w3 — Phase 9: exact proof that a = #{x : m_x = 2} <= 3 (no size-22 row-fibre pattern with a >= 4)

Worker `c7-l-w3` (Pod L, task-94), Phase 9. Target: the histogram class
`a = |{x : m_x = 2}| >= 4` for size-22 row-fibre patterns
`m in {0,1,2}^49`, `sum m = 22`, clique constraints `sum_{v in C} m_v <= 4`
for all 1379 maximal cliques `C` of `Q=Q_(1,2,3)`.

## Exact result (computer-assisted MILP proof)

**`a >= 4` is infeasible: every feasible size-22 row-fibre pattern has
`a <= 3`.** Proved by the exact HiGHS MILP in
`scripts/max_twos_milp.py` (`outputs/max_twos_milp.json`,
`outputs/max_twos_milp_log.txt`):

* binary variables `u_i = 1_{m_i >= 1}`, `w_i = 1_{m_i = 2}`,
  `m_i = u_i + w_i in {0,1,2}`; constraints `w_i <= u_i`,
  `sum_i (u_i + w_i) = 22`, `sum_{v in C} m_v <= 4` for all 1379 maximal
  cliques `C`;
* objective: **maximize `sum_i w_i = a`**;
* HiGHS returned **`HighsModelStatus.kOptimal`** with objective
  **`max a = 3`** (elapsed 84.9 s; an independent earlier run of the same
  model returned kOptimal with `-3` for the same maximization, i.e. `a=3`).
* Optimal witness (`a=3`, 16 ones, 3 twos) is recorded in the JSON and
  verified: `sum=22`, entries in `{0,1,2}`, all 1379 clique sums `<=4`,
  `w<=u` (`witness_valid: true`).
* Logic: if any feasible pattern had `a>=4`, the maximization objective
  would be `>=4`, contradicting the optimal value 3. Hence **`a>=4` has no
  solution**; no `a>=4` counterexample exists.

## Combination with Phase 8

Phase-8 synthesis reported exact fixed-`W` HiGHS infeasibility for all
`a=1` (1 rep), `a=2` (10 reps), `a=3` (198 reps) cases up to stabilizer.
Together with the present proof of `a>=4` infeasibility, **all nonbinary
patterns (`a>=1`) are now excluded**: any feasible size-22 row-fibre pattern
must be a binary `a=0` support (84 known `Aut(Q)`-orbits, 22589 raw binary
images of the known 90-orbit union). The binary `a=0` case remains open
(no proof of only-84 binary orbits); no 22-set and no `M22_FOUND`.

Consequently the rigorous interval is unchanged:
`21 <= alpha(Q^2) <= 22` (`alpha(G') in [20,21]`); no proof of
`alpha(Q^2)<=21` and no `Theta`/`Theta(C7)` claim is made.

## Files

* `scripts/max_twos_milp.py` → `outputs/max_twos_milp.json`,
  `outputs/max_twos_milp_log.txt`: exact MILP model, status kOptimal,
  max a=3, verified witness, `a_ge4_infeasible: true`.
* `outputs/max_cliques.txt` — 1379 maximal cliques (49 size8 +1330 size7)
  used by the model.
* `README.md`, `submission.json`.

No binaries or scratch left. Reproduce with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/max_twos_milp.py`.
