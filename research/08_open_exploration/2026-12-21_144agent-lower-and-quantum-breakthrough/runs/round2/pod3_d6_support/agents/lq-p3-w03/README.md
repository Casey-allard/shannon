# lq-p3-w03 — Round 2 exact single 5D-layer releases and star release around d6 M=1120

Pod 3 Round-2 reallocation, task-31 (`lq-pod3,lq-reallocate`), tree
`tree-cf3b9aaf4be9b9c1`. Write scope: only this agent directory. No new
workers, no git, no installs, pinned interpreter
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Outcome

Starting from the verified Round-1 intermediate record
`runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json` (file sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`, d=6,
M=1120), **no improvement >1120 was found**:

- **42/42 single 5D-layer releases solved to proven optimum** by HiGHS MILP
  (binary variables, all conflict-edge constraints `x_u+x_v<=1`,
  `mip_rel_gap=0.0`, `status=Optimal`, `mip_gap=0.0`). For every one of the
  42 layers, `opt == current layer size`; `sum opt = sum cur = 6 × 1120 =
  6720` (each point appears once per coordinate; per-coordinate sums are 1120).
  All selected layer sets were independently checked to be pairwise
  non-conflicting in Z7^5.
- **Exact blocker-count census** over all 117,649 vertices of Z7^6: 0 vertices
  with 0 blockers (witness is maximal/dominating); 1358 vertices with exactly
  1 blocker (1120 are the witness points themselves + 238 unique non-witness
  vertices); distribution from 1 to 19 blockers (full histogram below).
- **Single-point star release over unique-blocker vertices** was solved exactly
  for all 234 witness points that have any unique-blocker vertices:
  230 blockers own 1 unique vertex, 4 blockers own 2 unique vertices (all other
  886 blockers own 0). Every star MIS has size 1 (`{p}` itself, gain 0), so no
  single-point star release yields M=1121 (even the four 2-vertex pairs are
  mutually conflicting). Max gain 0, improving 0.
- **No witness M>1120 exists to save** from these exact subproblems; the best
  verified integer record remains M=1120 (intermediate only, below the
  certified-baseline threshold M>=1198 for d=6). No global optimality claim is
  made: the exact bounds are only for the explicitly solved single-layer and
  single-point star subproblems.
- Base input M=1120 was re-verified by our two independent exact methods and by
  the shared verifier: 1 checked, 1 passed, `accepted_as_certificate: 1`
  (`base_shared_verifier_report.json`).

## Exact layer-release results

For layer `(j,c)` (coordinate j fixed to value c), all points with `x_j != c`
are frozen; candidates are vertices of the 5D layer not in the closed
`3^5`-neighbourhood of any frozen point; edges are exact conflict pairs among
candidate vertices (cyclic coordinate distance `<=1` in all 5 coordinates).
Current layer points are a subset of the candidates. Times are HiGHS MILP wall
times for the layer.

| coord j | cur layer sizes c=0..6 | cand sizes c=0..6 | edges c=0..6 | opt c=0..6 | sum cur/opt | optimal all |
|---:|---|---|---|---|---|---|
| 0 | 197,145,208,84,213,122,151 | 1271,674,1524,341,1850,375,535 | 22027,11154,34800,3459,52350,2365,4984 | 197,145,208,84,213,122,151 | 1120/1120 | yes |
| 1 | 160,164,160,164,159,153,160 | 681,714,694,721,842,818,791 | 7826,7672,8588,7389,11924,8316,9781 | 160,164,160,164,159,153,160 | 1120/1120 | yes |
| 2 | 162,158,160,162,157,163,158 | 730,559,712,900,811,747,600 | 10290,4339,8532,10639,7972,10269,4640 | 162,158,160,162,157,163,158 | 1120/1120 | yes |
| 3 | 154,168,155,164,158,160,161 | 841,765,601,690,629,682,976 | 10462,9182,5677,8226,6297,8968,13326 | 154,168,155,164,158,160,161 | 1120/1120 | yes |
| 4 | 157,157,165,157,163,157,164 | 748,1055,804,710,554,445,595 | 8054,19787,11865,8880,5152,2553,4916 | 157,157,165,157,163,157,164 | 1120/1120 | yes |
| 5 | 161,158,162,159,162,155,163 | 694,594,684,579,869,764,738 | 8535,4584,8598,4902,11416,7589,7964 | 161,158,162,159,162,155,163 | 1120/1120 | yes |

Total MILP time 160.46 s; all 42 records:
`optimal=true`, status `0:Optimization terminated successfully. (HiGHS Status
7: Optimal)`, `mip_gap=0.0`, `mip_dual_bound=-opt`, selected size = opt,
selected set verified independent. Full per-layer records (including
`mip_node_count`, `selected_sum_x`, times) are in `layer_results.json`.

## Exact blocker-count census (all Z7^6 vertices)

`blockers(v) = S ∩ N[v]` where `N[v]` is the closed cyclic `L∞<=1`
3^6-box (729 cells). Exact histogram `(blockers: #vertices)`:

| blockers | vertices | blockers | vertices | blockers | vertices | blockers | vertices |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1358 | 6 | 19122 | 11 | 4506 | 16 | 58 |
| 2 | 1513 | 7 | 19910 | 12 | 2301 | 17 | 32 |
| 3 | 4625 | 8 | 16855 | 13 | 1052 | 18 | 9 |
| 4 | 10158 | 9 | 12353 | 14 | 461 | 19 | 2 |
| 5 | 15156 | 10 | 7992 | 15 | 186 | | |

(Sum = 117,649; count 0 = 0; count 1 = 1358 = 1120 in S + 238 distinct
non-S unique-blocker vertices. 234 blockers own unique vertices: histogram
unique-per-blocker `{1:230, 2:4}`; 886 blockers own none. All 234 stars solved
exactly: star MIS size histogram `{1:234}`, max gain 0, no improving star.)

## Files

| file | contents |
|---|---|
| `exact_utils.py` | witness loader, canonical sha256, direct cyclic + big-int bitmask two exact verifiers, exact baseline comparison |
| `layer_release.py` / `layer_results.json` / `layer_release.log` | 42 exact single-layer release MILPs, per-layer opt/cand/edges/status/dual/time, captured stdout |
| `blocker_star_census.py` / `blocker_star_census.json` | exact census, unique-blocker ownership, exact 234 star MIS solves |
| `base_shared_verifier_report.json` / `base_shared_verifier_stdout.txt` | shared verifier accepted the base M1120 witness (`checks/verify_lower_and_quantum.py --witness ...`) |

No witness JSON was created because no set >1120 was found. Hashes of all
outputs and the base witness are recorded in `submission.json`.

## Exact commands run

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w03
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error blocker_star_census.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error layer_release.py > layer_release.log 2>&1
cd ../../../..
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json \
  --json-out runs/round2/pod3_d6_support/agents/lq-p3-w03/base_shared_verifier_report.json
```

## Limitations / honest status

- These are exact optima only for the 42 frozen single-5D-layer subproblems
  and the 234 single-point star subproblems around M=1120; they do not imply
  global optimality of M=1108/1120 and do not exclude multi-layer exchange or
  larger LNS moves.
- d6 certified-baseline threshold is M>=1198; M=1120 is an intermediate
  integer record only, unchanged by this work. No corridor movement.
- MILP optimality is HiGHS's exact branch-and-bound status with
  `mip_rel_gap=0.0`; every returned layer solution was independently checked
  pairwise for conflicts and every current layer provides a matching lower
  bound (`opt >= cur` asserted), with `opt=cur` in all cases.
