# lq-p2-w21 — Round-2 full-graph clique MILP attack on `d=5, M=368`

**Agent:** `lq-p2-w21` (Pod 2 reallocated to direct discrete `Z_7^5`).
**Result:** No `M=368` witness found by this track. No record claimed.
**Status:** `numerical` — exact maximal-clique formulation + solver time limits;
LP relaxation solved and matched the exact uniform-clique dual bound; MILP hit
its time limit without an incumbent.

## Formulation

Graph: `G = C_7^{strong 5}`, vertices `Z_7^5` (`16,807`), conflict edges are
pairs whose difference lies in `{-1,0,1}^5`.  Exact edge count:
`16807 * 242 / 2 = 2,033,647`.

Maximal cliques of the strong product are products of one edge of `C_7` in
each coordinate: `7^5 = 16,807` cliques, each of size `2^5 = 32`.  Every edge
lies in at least one such clique, so on binary `x_v` the clique constraints
`sum_{v in Q} x_v <= 1` (all 16,807 `Q`) are exactly equivalent to all
2,033,647 edge constraints while using only `16,807 * 32 = 537,824` nonzeros.

Model in `milp_clique_d5.py` (SciPy 1.18.1 `scipy.optimize.milp`, HiGHS 1.12.0):
- `16,807` binary variables; `16,807` clique rows of 32 nonzeros each; plus one
  cardinality row `sum_v x_v >= 368`.  Total `16,808` rows, `554,631` nonzeros.
- Translation symmetry: WLOG fix `x_0 = 1`; the 242 neighbours of the origin are
  fixed to `0`.  (Any nonempty independent set can be translated so that it
  contains the origin.)
- Objective: maximize `sum_v x_v` (SciPy minimizes `-sum_v x_v`).
- Model construction time: `13.7–19.6 s` on CPU, single-thread BLAS.

## Exact LP bound

Summing all 16,807 clique rows counts each vertex exactly `2^5 = 32` times, so
every LP-feasible `x >= 0` satisfies

```
32 * sum_v x_v <= 16,807   ==>   sum_v x_v <= 16,807/32 = 525.21875.
```

The constant solution `x_v = 1/32` attains equality. For the un-fixed full LP
this is therefore the exact optimum. The solver confirmation
(`solve_lp_ipm.py`, HiGHS interior point, `13.1 s`) returned
`status = Optimal`, `max sum = 525.21875`, exactly matching the rational dual
bound.  (For the origin-fixed model, dual simplex with presolve did not finish
within a 120 s limit; the generic full-graph LP optimum is 525.21875.)

## MILP runs and honest status

All runs are CPU, single-thread environment as required.  No integer incumbent
was returned by any run; in particular **no point set of size 368 was found**.

1. **Presolve on, 180 s limit** (`captured_milp_run.txt`):
   HiGHS printed `Presolving model`, reduced to `16776 rows / 16564 cols /
   546612 nonzeros` after ~4 s, then did not return within ~260 s wall time;
   it was terminated. No incumbent or dual bound was produced.
2. **Presolve off, 60 s limit** (`captured_milp_run_nopresolve.txt`,
   `milp_clique_result.json`):
   - Status: `Time limit reached` (`status=1`), `success=false`.
   - `primal bound = inf` / no feasible incumbent; `mip_node_count=0`.
   - `dual bound = -16565` in minimization form (i.e. the trivial model upper
     bound `sum x_v <= 16565` after fixing 242 variables to 0); no useful
     tightened dual bound.
   - Root LP had only reached `2474` simplex iterations at `60.19 s`; B&B had
     not started (0 nodes).  Thus this run proves nothing about `M=368`
     feasibility and nothing about the exact optimum.
3. **LP with interior point** (`captured_lp_ipm.txt`, `lp_ipm_result.json`):
   `status=0`, optimal `max_sum=525.21875` in `13.136 s` after `11.54 s`
   model build.  This is the only clean solver bound obtained and is the
   expected clique-cover LP bound; it is far above the integer target 368.

## Conclusion

- Full-graph clique-compressed MILP model is built and runnable; all artifacts
  are in this directory.
- LP bound: `525.21875` (exact rational `16807/32`).
- MILP: time-limited, no feasible incumbent, dual bound still trivial
  (`16565` max-sum bound in the presolve-off run); **no proof of infeasibility
  of M=368 and no M=368 witness**.
- No `WITNESS_FORMAT` witness was emitted because no >=368 incumbent appeared.
- No torus/lattice/Bragg work was done in Round 2; no writes outside this
  assigned directory.

## Files / reproduction

Run with:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`

- `milp_clique_d5.py` — builds exact clique model; `--lp-only` runs two
  continuous relaxation attempts; `--time-limit 60 --no-presolve --disp` runs
  the bounded MILP; winner extraction and exact `pod2_exact` verification is
  coded for any incumbent >=368 (none occurred).
- `solve_lp_ipm.py` — standalone HiGHS interior-point LP bound check.
- `milp_clique_lp_only.json`, `captured_milp_lp.txt` — dual-simplex LP attempts
  both time-limited with no primal value.
- `milp_clique_result.json`, `captured_milp_run_nopresolve.txt` — 60 s MILP run.
- `captured_milp_run.txt` — presolve-on run (stopped while presolve stalled).
- `lp_ipm_result.json`, `captured_lp_ipm.txt` — optimal LP bound receipt.
- `submission.json` — final valid-status metadata.
