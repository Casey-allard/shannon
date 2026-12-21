# lq-p3-w13 — Round 2: restricted full-pool blocker-count exchange MILP around d=6 M=1120

Pod `pod3_d6_support`, Round 2, agent `lq-p3-w13`; timeline tree `tree-cf3b9aaf4be9b9c1`,
tasks `lq-pod3,lq-reallocate`, shared task `task-31`. Write scope:
`runs/round2/pod3_d6_support/agents/lq-p3-w13/` (only files here were created/modified).

**Base object** (read-only): `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`
(`witness_id=lq-p1-w09-d6-M1120-lns-v1`, d=6, M=1120). Re-verified here by two exact
methods: packed `7^6` bitset closed-neighbourhood count (0 violations, max count 1) and
direct cyclic-coordinate Chebyshev pairwise (626,640 pairs, 0 conflicts).

Environment for every run:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

## Model

Let S be the 1120-point set. For an outside vertex v, its **blocker set**
B(v) = {s in S : v is in the closed 3^6-neighbourhood of s}; **blocker count** = |B(v)|.
Distribution over the 117,649 vertices outside S (max 13; sum = 1120*729 = 816,480):

| blocker count c | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | >=12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| outside vertices | 0 | 238 | 1513 | 4625 | 10158 | 15156 | 19122 | 19910 | 16855 | 12353 | 7992 | 4506 | 4101 |

Hence no outside vertex is addable for free (all have >=1 blocker; S is maximal).

For k=1..4, **pool** `P_k = {v not in S : |B(v)| <= k}`; all pool sizes and graph stats are
in `pool_stats.json`:

| k | pool size | S-pool incidences | pool-pool conflict edges |
|---:|---:|---:|---:|
| 1 | 238 | 238 | 106 |
| 2 | 1,751 | 3,264 | 5,410 |
| 3 | 6,376 | 17,139 | 95,407 |
| 4 | 16,534 | 57,771 | 689,553 |

**Exchange MILP** (built in `step2_exchange_milp.build_instance`):
- variables `drop_s in {0,1}` for s in S (1120) and `add_v in {0,1}` for v in P_k;
- `add_v <= drop_s` for every s in B(v)  (if v is added, every blocker must be dropped);
- `add_i + add_j <= 1` for every pool-pool conflict edge;
- target constraint `sum_s drop_s - sum_v add_v <= -1` (equivalent to new M >= 1121);
- objective minimize `sum_s drop_s - sum_v add_v` = removals - additions;
- solver HiGHS via `scipy.optimize.milp` with documented `time_limit` and `mip_rel_gap=0`.
  The pool is fixed relative to the original S (restricted exchange): vertices with more
  than k blockers are never added even if some original blockers are dropped.

## MILP results (status / incumbent / dual bound)

`milp_summary.json` (target-constrained model, SciPy/HiGHS):

| pool | vars | rows (blocker + conflict) | time limit | status | incumbent (fun / new M) | dual bound | solve s | outcome |
|---:|---:|---|---:|---|---|---|---:|---|
| k=1 | 1,358 | 238 + 106 | 30 s | **2 = Infeasible** | none | none | 0.09 | **exactly no exchange >1120 in P_1** |
| k=2 | 2,871 | 3,264 + 5,410 | 30 s | **2 = Infeasible** | none | none | 5.33 | **exactly no exchange >1120 in P_2** |
| k=3 | 7,496 | 17,139 + 95,407 | 60 s | 1 = Time limit reached | none (primal none) | none (null) | 71.75 | unknown/open; no improvement found |
| k=4 | 17,654 | 57,771 + 689,553 | — | **not run** (stopped at wrap-up after pool construction) | — | — | — | pool stats only |

`highspy_plain_summary.json` (plain objective, no target constraint, **warm-started** with
base solution drop=add=0 via `Highs.setSolution`, status `kOk`):

| pool | status | incumbent objective (= removals-additions) | dual bound | gap | nodes | solve s |
|---:|---|---:|---:|---:|---:|---:|
| k=1 | Optimal | 0 | 0 | 0 | 0 | 0.10 |
| k=2 | Optimal | 0 | 0 | 0 | 1 | 2.81 |

Both confirm independently that the maximum exchange gain in P_1 / P_2 is exactly 0
(objective >= 0, optimum 0), i.e. no improvement >1120 exists using only outside vertices
with <=2 blockers. The k=1 HiGHS optimum had an alternate 4-drop/4-add solution with
new_M=1120 (objective 0).

**Drop-capped variants** (`milp_dropcap_k3.json`, `milp_dropcap_k3_cap2.json`):
- `k=3, drop_cap=2`: pool restricted to blockers<=2 (1,751 vertices; same model as k=2
  plus redundant drop cap). First run (background job output, not preserved in JSON):
  status **Infeasible**, 17.0 s. Repeat identical run (`milp_dropcap_k3_cap2.json`):
  status **1 Time limit reached** (21.66 s), no incumbent/dual bound — solver timing
  non-deterministic under load; logical conclusion is already supplied by the exact k=2
  infeasibility.
- `k=3, drop_cap=3` (stored in `milp_dropcap_k3.json`): requested time limit 20 s,
  status 1 Time limit reached, no incumbent/dual bound. **HiGHS overran the 20 s request:
  measured `solve_seconds=610.9`** (presolve/long phase), recorded honestly.
- k=4 drop-capped runs were started then aborted at the wrap-up order; no k=4 MILP result.

## Witnesses / verifier

- **No M > 1120 witness was found.** All solved pools (k=1,2 exact; k=3/4 open) yielded
  no improving exchange; there is no new witness file to save.
- Base witness re-verified by two exact methods (`d6lib.py`, `pool_stats.json`).
- `step2_exchange_milp.run_shared_verifier` wires the shared verifier
  `checks/verify_lower_and_quantum.py --witness PATH --json-out ...` for any future
  extracted M>1120 witness; it was not triggered because no improving incumbent exists.
- Baseline note: d=6 threshold to beat certified baseline is M>=1198
  (`1198^(1/6)=3.2589382857 > 3.2588407547461085`). M=1120 is an intermediate record
  only; M>1120 would be a new intermediate integer record but still below baseline until 1198.

## Files

- `d6lib.py` — load/encode d6 base witness, blocker counts, pool construction, two-method exact verifier, baseline test.
- `step1_pool_stats.py` → `pool_stats.json` (histogram, pool sizes, pool graph stats; also re-verifies base M=1120).
- `step2_exchange_milp.py` → `milp_summary.json`, `milp_dropcap_k3.json`, `milp_dropcap_k3_cap2.json`. Includes greedy warm-start heuristic (`greedy_exchange_heuristic`; gain 0 on k=1..3), witness writer + shared-verifier runner.
- `step3_highspy_warmstart.py` → `highspy_plain_summary.json` (highspy, base-solution warm start, plain objective, optimal 0 for k=1,2).
- `README.md`, `submission.json`.

## Honest limitations / Round-3 notes

- Only k=1,2 are **exactly certified** to admit no improving exchange (P_1, P_2
  infeasible under target >1120; plain warm-started optimum 0). k=3 and k=4 remain open:
  no incumbent improvement and no dual bound were obtained before the time limit/wrap-up.
- HiGHS `time_limit` was not reliably honored in one drop-capped k=3 run (20 s requested,
  610.9 s measured); future runs should use `presolve=off` or a hard process timeout and
  smaller restricted pools.
- Pools are defined relative to the original S; adding a vertex with >k original blockers
  after dropping some of them is outside the k-model. The k=4 pool (16,534 vertices,
  689,553 pool edges) is the largest constructed here and was not solved.
- Heuristic exchange search inside pools found gain 0 everywhere it ran.
