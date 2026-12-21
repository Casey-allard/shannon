# lq-p1-w07 — d=6 large-neighborhood / tabu search from the M=1118 seed

## Result (honest negative search result)

- **Best verified M at d=6: `1118`** — this is the read-only campaign seed
  `seeds/d6_M1118.txt` (`sha256=44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a`),
  re-verified by two independent exact methods.
- **No independent set of size `M > 1118` was found** by any deterministic LNS
  probe in this workspace. Therefore no new `witness_d6_M*.json` is claimed or
  saved, and the d=6 integer record remains at the input `M=1118`.
- `M=1118` is **below** the certified-baseline threshold at d=6: exact rational
  check gives `1118 < 3.2588407547461085^6 < 1198`, so this work does **not**
  improve the certified lower bound `Theta(C7) >= 3.2588407547461085`. The
  minimal d=6 size that would beat the certified baseline is `M=1198`.
- Status: `numerical` (negative heuristic LNS search; exact verification of the
  input seed and final search state). No convex/spectral upper-bound claim or
  closed-bucket construction is involved.

## Exact evidence (`output.txt` / `output.json`)

Reproduce all reported numbers with the pinned interpreter:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
TMPDIR=/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error final_summary.py
```

Captured run (`output.txt`, about 29 s):

- **Exact method 1 (direct cyclic Chebyshev pair test):** PASS —
  `1118 points, 624403 pairs, all separated`.
- **Exact method 2 (big-integer bitmask, 729 closed-neighborhood offsets):**
  PASS — `1118 points, 729-offset big-int bitmask intersection exact`.
- Occupancy array over `Z_7^6`: `N=117649`, forbidden offsets `K=3^6=729`,
  `cnt min/max/sum = 1/18/815022` (`cnt.sum = M*K` exact).
- Seed is **maximal**: `0` vertices with `cnt==0`.
- **1-for-2 check:** removing any one of the 1118 points frees only `1..3`
  vertices (mean `1.1959`) and yields `0` non-conflicting free pairs; the seed
  is 1-for-2 locally optimal.
- Slice histograms: coordinate 0 is skewed `[202,149,198,141,134,199,95]`;
  coordinates 1..5 are nearly balanced (all entries 150..166 within each).
- **Random-removal exact-MIS LNS** (`k=1,2,3,4,6,8,12,16,20`, 30 deterministic
  trials each, random seed 777): every move had `gain=0` (`max_gain=0` for all
  k); maximum freed-pool sizes ranged from `2` (k=1) to `31` (k=20).
- **Kick moves** (remove all selected conflict-neighbors of a random vertex and
  reoptimize on the freed pool): 300 trials, `k` mean `7.06` / max `15`,
  `max_F=41`, gain histogram `{-2:1, -1:8, 0:291}`, best gain `0`.
- **All two-coordinate pair fibers** (`C(6,2)*7*7=735` fibers, 732 nonempty,
  mean occupied points `23.06`, each reoptimized with exact MIS on the freed
  pool): best gain `0`; no improvement.
- Final searched state still `M=1118` and again passes both exact verification
  methods.

## Scripts and method

All files are in this directory; nothing outside it is modified.

- `z7core.py` — `Z_7^d` flattening/unflattening, precomputed shifted-copy
  neighbor-index tables, incremental occupancy/forbidden-count updates, and
  the two independent exact verifiers (`verify_direct`, `verify_bitmask`).
- `final_summary.py` — reproducible final summary producing `output.txt` and
  `output.json` (all numbers quoted above).
- `lns_exact_probe.py` — conflict-matrix builder and exact maximum independent
  set on a freed pool via Tomita-style branch-and-bound maximum clique on the
  compatibility graph (bitset coloring bound; node limit honoured).
- `lns_exact_probe2.py` — bounded sectioned exact-MIS probe driver used during
  development (`small`, `fibers`, `kicks`).
- `probe_seed.py` — seed occupancy, slice histograms, maximality and 1-for-2
  probe.
- `probe_lns.py` — initial randomized greedy ruin-and-recreate probe
  (`greedy_fill` helper is imported by later probes).
- `probe_spatial.py` — exploratory spatial/fiber greedy LNS probes (L_inf
  balls, L1 nearest-k neighborhoods, pair fibers). These greedy probes were
  dominated by the exact-MIS reoptimization used in `final_summary.py`.
- `output.txt` — captured exact run log of `final_summary.py`.
- `output.json` — machine-readable exact summary of the same run.

## Why this is not a proof of impossibility

The probes are heuristic large-neighborhood moves from one seed (random
removals, kick neighborhoods, and all pair fibers, plus the earlier spatial
probes). They establish only that these neighborhoods contain no improving
replacement; they do **not** rule out an `M >= 1119` packing reachable by a
larger or differently structured rearrangement. Any claim of `M >= 1119`
requires an explicit `witness_d6_M*.json` in `WITNESS_FORMAT.md` format that
passes both exact verifiers and the independent Pod-6 verifier; no such
candidate was found here.

## Falsifier

- A verified 0-conflict set of `M >= 1119` integer points in `Z_7^6` would
  refute the negative finding "no improvement over 1118 found".
- Re-running `final_summary.py` with the pinned command should reproduce
  `best_verified_M = 1118`, `improvement_over_seed_found = false`, and all
  probe `max_gain = 0`; any `gain > 0` or failed exact verification contradicts
  the captured output.

## Closed-bucket check

Direct discrete lower-bound witness search only. No classical upper-bound
engine from Buckets 1–37 is proposed or used; closed lines `POD1C`,
`T4-SHEARER-TC-1118`, and single-vertex `P3^⊠d` local-field variance floors are
not invoked. The seed is read-only input and no new record is overclaimed.
