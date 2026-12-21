# lq-p3-w21 — independent d=5 M>=368 fiber / slab / MILP assault from seed M=367

**Timeline:** tree `tree-cf3b9aaf4be9b9c1`, task group `lq-pod3`, shared task `task-24`.
**Pod:** `pod3_blowup`. **Write scope:** only this agent directory. No subagents spawned, no git, no installs.

## Bottom line

- **No independent set of size >= 368 was found; no baseline-beating witness exists in this agent directory.**
- The read-only seed `seeds/d5_M367.txt` (sha256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`) is exactly verified 0-conflict size **367** by two independent exact methods.
- Exact HiGHS MILP subproblems proved **no improvement** over 367 inside:
  - all 3,430 fixed-3-coordinate 49-cell `C7^2` slices (max gain 0);
  - all 490 fixed-2-coordinate 343-cell `C7^3` slabs (max gain -3);
  - all 35 fixed-1-coordinate 2,401-cell `C7^4` layers (max gain -7);
  - the entire seed union `{outside vertices with <=2 conflicts with seed}` (K=2 exchange MILP: optimum exactly 367; one alternative optimum replaces seed IDs 240 and 287 with 2 outside vertices);
  - the entire `<=1`-conflict pool (K=1 exchange MILP: optimum 367);
  - exhaustive small-removal exchanges removing `k<=3` seed vertices (all 7 / 248 / 3,422 candidate removal sets; max gain -1 at k=3).
- **Undecided / not a proof of global optimality:** the K=3 full-pool exchange MILP (seed + all 1,742 outside vertices with <=3 conflicts; 2,109 binary variables, 24,935 conflict constraints) hit the 240 s HiGHS time limit after ~276 s wall under heavy host load (load average ~238), with dual bound 373 and an unhelpful incumbent 63. Coordinate-band regions (width 2 or 3 in one coordinate; |F|~500-670 and ~2,800-3,014) were scanned but not MILP-solved. Exhaustive small-removal at k>=4 was not run.

Status in `submission.json`: `computer-assisted (exact arithmetic)` for the verified exact negative subproblem certificates. Best exact size: **367** (the seed itself; no new witness). Baseline threshold for a d=5 improvement is **M>=368** (`368^(1/5)=3.259639... > 3.2588407547461085`), so 367 does not beat the certified lower bound.

## Exact commands (pinned interpreter, no pycache, warnings-as-errors)

Run from this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_seed_structure.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_exchange_milp.py 1 60
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_exchange_milp.py 2 90
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_exchange_milp.py 3 240
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_lns_scan.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_lns_milp.py slabs 30
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_lns_milp.py layers 30
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_lns_milp.py slices 10
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_exchange_smallR.py 3
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 06_summarize.py
```

Captured stdout logs are under `results/*.stdout.txt`; structured outputs are the JSON files under `results/`.

## 1. Seed verification and structure (`01_seed_structure.py` → `results/seed_structure.json`)

- Seed: 367 distinct 5-tuples in `[0,6]^5`.
- Check A (big-int bitmask, closed 3^5 neighborhood): for every codeword `p`, `N[p] & S == {p}`. PASS. (Neighborhoods may overlap; the check is the exact `N[p]∩S={p}` condition, not sum-of-weights.)
- Check B (direct cyclic pairwise): all 67,161 pairs have max cyclic coordinate distance >=2; minimum Chebyshev separation = 2. PASS.
- Conflict counts over all 16,807 vertices: exact background `c(v)=|I∩N[v]|` computed by marking all 367 closed 3^5 neighborhoods.
  - Outside vertices: 16,440. Distribution `c`: `{1:7, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68}`. Minimum outside conflict count is 1 (seed is maximal: no vertex with 0 conflicts).
  - Outside conflict graph: 16,440 vertices, 1,944,833 edges; total outside degrees 3,889,666 (`deg_out(v)=242-c(v)`). Seed-seed conflict pairs = 0.
- 1D slices (per fixed coordinate): all 49-56 per slice; e.g. coord0 `[54,52,54,53,52,52,50]`.
- Fix-3-coordinate 2D slices (49 cells each): 3,430 slices; sizes mostly 0/1/2 with a few 3s and one 4 (`fixed [1,2,3], vals [2,2,2]`-type slice; see JSON).
- Fix-2-coordinate `C7^3` fibers (343 cells each): 490 fibers, all nonempty; sizes 4-11 (`hist` in JSON).
- Fix-1-coordinate `C7^4` layers: 35 layers; 49-56 points each.

## 2. Exchange MILP on seed + low-conflict pools (`02_exchange_milp.py`)

Variables: 367 seed indicators + outside indicators with `c(v)<=K`; constraints `x_u+x_v<=1` for every conflict edge in the induced subgraph; minimize `-sum x` (HiGHS via `scipy.optimize.milp`, `mip_rel_gap=0`, `time_limit`).

| K | pool outside | vars | conflict rows | status | best/objective | gap/dual bound | wall solve |
|---:|---:|---:|---:|---|---:|---|---:|
| 1 | 7 | 374 | 9 | **optimal** | **367** | 0 | 0.03 s |
| 2 | 238 | 605 | 1,152 | **optimal** | **367** | 0 | 0.08 s |
| 3 | 1,742 | 2,109 | 24,935 | **time_limit** (240 s) | incumbent 63 (not a solution of interest) | dual bound 373, gap 4.92 | 276 s |

- K=1: optimal 367 (selected all 367 seed, 0 outside).
- K=2: optimal 367; an alternative optimum selects 365 seed + 2 outside vertices, removing seed IDs **[240, 287]**; verified independent by both exact methods.
- K=3: **no conclusion** from the timed-out run; HiGHS returned an incumbent of size 63, not an improvement, and dual bound 373 does not rule out 368. A longer run or stronger formulation is needed for this pool.

## 3. LNS scan and exact destroy-and-reoptimize MILP (`03_lns_scan.py`, `04_lns_milp.py`)

For a region B: `R = seed ∩ B`; `F(B) = {v in B \ I : C(v) subset R}` is exactly the set of cells in B that conflict with no kept seed vertex. Solving `alpha(F)` exactly gives best size `367 - |R| + alpha(F)`; gain `= alpha(F) - |R|`.

| region family | regions | wall | status | max |F| | max gain | positive-gain regions |
|---|---:|---:|---|---:|---:|---:|
| fix-3 `C7^2` slices (49 cells) | 3,430 | 3.4 s | 3240 empty, 184 optimal(no edges), 6 optimal | 4 | 0 | 0 |
| fix-2 `C7^3` slabs (343 cells) | 490 | 3.2 s | 147 empty, 192 optimal(no edges), 151 optimal | 13 | -3 | 0 |
| fix-1 `C7^4` layers (2401 cells) | 35 | 5.4 s | 35 optimal | 113 | -7 | 0 |

Every subproblem above was solved to HiGHS optimality; no region admits a strict improvement. The best (least negative) top rows are in the result JSON (`lns_milp_*.json`). The scan also recorded coordinate bands of width 2 (`|F|~499-671`, `r~104-112`) and width 3 (`|F|~2846-3014`, `r~156-163`); **these bands were not MILP-solved** (deferred, not a kill). `lns_scan.json` has full histograms.

## 4. Exhaustive small-removal exchange (`05_exchange_smallR.py 3` → `results/exchange_smallR_*.json`)

Theory: if `I'` is an independent set with `I' \\ I = A`, `I \\ I' = R`, then `A` is independent in the outside conflict graph and every `a in A` has `C(a) = N_I(a) subset R`. Hence `A subset P(R) := {v outside : C(v) subset R}`, and improvement (+1) requires `alpha(P(R)) >= |R|+1`. If `R` is the minimal removed set, `R = union_{a in A} C(a)`; the script enumerates every `R` of size `k` that is a union of conflict sets for `k<=3`, computes `P(R)` by exact subset lookup, solves its MIS exactly with a bitset branch-and-bound, and verifies any candidate with both exact checks.

| k | candidate R sets of size k | with `|P(R)|>=k+1` | max `|P(R)|` | max gain `alpha-k` | gain histogram |
|---:|---:|---:|---:|---:|---|
| 1 | 7 | 0 | 0 | — | — |
| 2 | 248 | 0 | 0 | — | — |
| 3 | 3,422 | 30 | 5 | **-1** | `-1:15, -2:15` |

No improvement for any exchange removing at most 3 seed vertices. (This is exact for that exchange family; k>=4 not run. Note the small-removal result is consistent with the K<=2 full-pool MILP optima.)

## 5. Attempts not completed / honest limitations

1. **K=3 exchange MILP**: time limit reached (see table); not a certificate.
2. **Coordinate bands width 2/3**: scanned only; no MILP statuses.
3. **Exhaustive small-removal k>=4**: not run. A k=4 union-closure enumerator is sketched in the script but was not executed; no claim is made beyond k<=3.
4. **Global max alpha(C7^5)**: not decided. We did **not** prove max <=367; we proved exact local no-improvement statements listed above, all relative to the fixed seed 367.
5. Environment: host load average was ~238 (many campaign agents); wall times are inflated and the K=3 time limit is solver-wall-time, not a proof of difficulty in wall terms.

## 6. Files

- `01_seed_structure.py` → `results/seed_structure.json`, `results/seed_structure.stdout.txt`
- `02_exchange_milp.py` → `results/exchange_K1.json`, `results/exchange_K2.json`, `results/exchange_K3.json` (captured stdout in README table; raw stdout for K runs was printed but not separately saved — JSON is authoritative)
- `03_lns_scan.py` → `results/lns_scan.json`, `results/lns_scan.stdout.txt`
- `04_lns_milp.py` → `results/lns_milp_slabs.json`, `results/lns_milp_layers.json`, `results/lns_milp_slices.json` plus `.stdout.txt`
- `05_exchange_smallR.py` → `results/exchange_smallR_k1.json`, `_k2.json`, `_k3.json`, `exchange_smallR_summary.json`, `exchange_smallR.stdout.txt`
- `06_summarize.py` → `results/attempt_ledger.json`, `results/file_hashes.json`
- `submission.json` — machine-readable summary.
- `witness/` — **absent / empty: no witness of size >=368 was found.** The only verified 367 record remains the read-only seed.

No files outside this agent directory were written. No git operations, no installs, no subagents.
