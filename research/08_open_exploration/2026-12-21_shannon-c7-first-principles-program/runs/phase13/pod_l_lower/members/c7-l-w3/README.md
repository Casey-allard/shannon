# c7-l-w3 — Phase 13: exact alpha = 14 for the two remaining tight quotient graphs (no alpha(C7^4)=108 assumption)

Worker `c7-l-w3` (Pod L, task-109), Phase 13. Targets:
`H=(0,1,2,3)` degree80 and `H=(1,1,2,2)` degree76, quotient graphs
`Q_H=C7^{⊠4}/H` on 343 vertices.

## Exact results (HiGHS MILP, kOptimal gap0 for both)

Both targets were solved to **exact optimum `alpha(Q_H) = 14`** by direct
independent-set MILP (343 binary variables, one edge row per edge of `Q_H`,
fix vertex0=1 WLOG by vertex-transitivity, maximize Σ x_i; no assumption on
`alpha(C7^4)`):

* **`H=(0,1,2,3)` (degree80, edges13720):**
  `HighsModelStatus.kOptimal`, incumbent **14**, dual bound **14**, gap0,
  **128.3 s** (`outputs/alpha_index4.log`; 4 HiGHS threads).
* **`H=(1,1,2,2)` (degree76, edges13034):**
  `HighsModelStatus.kOptimal`, incumbent **14**, dual bound **14**, gap0,
  **347.4 s** (`outputs/alpha_index3.log`; full witness in
  `outputs/alpha_quotients.json`).
* Consequently **no 15-set and no 16-set exist** in either graph; the
  previous brackets `[14,15]`/`[14,16]` are closed to exact `14`.
  The Phase-12 upper `alpha≤15` via `7α≤alpha(C7^4)=108` is not used and is
  superseded for these two types by the direct kOptimal proof.
* A feasibility run enforcing `Σx≥16` for `(1,1,2,2)` (`scripts/feas16_index3.py`)
  was started in parallel but stopped once the exact kOptimal14 result
  completed; it is not needed for the proof.

## Files

* `scripts/alpha_quotients13.py` — graph builder + HiGHS MILP (fix x0=1,
  4 threads, maximize independent set); logs:
  `outputs/alpha_index3.log`, `outputs/alpha_index4.log`.
* `outputs/alpha_quotients.json` — full index3 result incl. solution indices
  (`kOptimal`, 14, 347.38 s).
* `outputs/phase13_final.json` — combined final record for both target types:
  both `kOptimal`, incumbent14, bound14, gap0; conclusion exact alpha14 for
  both.
* `scripts/feas16_index3.py`, `outputs/feas16_index3.log` — auxiliary
  feasibility model (stopped; not used).
* `README.md`, `submission.json`.

No binaries or scratch files remain.
