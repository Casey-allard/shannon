# lq-p1-w07 — Round 2, d=6 LNS / plateau push from M=1120

## Result (honest negative search result)

- **Best verified d=6 M: `1120`** — the read-only Round-2 start witness
  `runs/round2/pod1_d6_push/START_d6_M1120.json`
  (`sha256=ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
  It passes the shared verifier `checks/verify_lower_and_quantum.py --witness`
  (both big-integer bitmask and direct cyclic methods; `ok: true`,
  `accepted_as_certificate: 1`) and my independent local two-method verifier.
- **No verified `M > 1120` witness was found.** Therefore no new
  `witness_d6_M*.json` was saved in this directory; the best remains the input
  `M=1120`. `M=1120` does **not** beat the certified baseline at d=6 (the
  minimal integer threshold is **M >= 1198**; shared verifier reports
  `beats_certified_baseline: false`, `minimal_integer_M_to_beat_baseline: 1198`).
- Status: `numerical` (negative heuristic search; exact verification of the
  start witness and final states). No upper-bound / closed-bucket construction
  is claimed.

## Captured exact evidence (`output.txt`, `output.json`, `logs/`)

### Start verification

- Local direct cyclic/Chebyshev method: `1120 points, 626640 pairs, all separated`.
- Local big-integer 729-offset bitmask method: `1120 points, 729-offset
  big-int bitmask intersection exact`.
- Shared verifier (`verify_start_shared.txt`): `ok: true`, passed 1/1, both
  `conflict_bigint_bitmask` and `conflict_direct_cyclic` true, methods agree,
  `beats_certified_baseline: false`.
- Occupancy over Z7^6: `N=117649`, `K=729`, `cnt sum=816480 = M*K`,
  `cnt min/max=1/19`, **0 free vertices** (maximal).
- Coordinate-0 slices are skewed: `[197,145,208,84,213,122,151]`; coordinates
  1..5 are balanced (all entries 153..168).
- **1-for-2 exchanges:** `0` improving pairs; removing one selected point frees
  1..3 vertices (mean 1.2125).

### Exact-MIS small destroy probes (`explore_start_output.txt`)

- Random removals `k=1,2,3,4,5,6,8,10,12,16,20,25`, 40 deterministic trials each
  (seed 20261221), exact maximum independent set on each freed pool
  (`F<=40`): every move had `gain=0`; max freed pool size ranged 2..37.
- 300 kick moves (remove selected conflict-neighbors of a random vertex, exact
  MIS/greedy refill): gain histogram `{-3: 1, 0: 299}`, best gain `0`.
- 1-for-2 global scan: 0 improving moves.

### Plateau (1-for-1 swap) random walk (`plateau_output.txt`)

- Seeded at M=1120; 295,000 attempted swap steps, 64,795 successful sideways
  swaps, global 1-for-2 scans every 250 steps: **0 improvements found**
  (run was terminated at the wrap-up instruction, partial log preserved).
- Seed start stats: cnt histogram
  `[0,1358,1513,4625,10158,15156,19122,19910,16855,12353,7992,4506,2301,1052,461,186,58,32,9,2]`;
  swappable alternatives per selected point: `[886,230,4]` (886 points had no
  immediate 1-for-1 swap alternative).

### Multi-restart LNS (`lns_push.py`, logs under `logs/`)

Move mix: 55% ball moves on low-blocker vertices (`cnt 2..9`), 30% random
removal `k=4..40`, 14.5% local blocker+random removal, 0.5% full coordinate
slice removal; greedy randomized refill with occasional min-degree ordering;
sideways moves accepted; small freed pools (`F<=24`) optionally exactly solved.
Three independent deterministic seeds, each `--time 600` (one pinned Python
process each):

| seed | tag | iterations | accepted | sideways | gains | slices | best M | seconds |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 301 | fast (`exact-cap 0`) | 48,150 | 39,987 | 39,987 | **0** | 251 | 1120 | 600 |
| 302 | fast (`exact-cap 0`) | 47,628 | 39,767 | 39,767 | **0** | 235 | 1120 | 600 |
| 303 | exact (`exact-cap 24`) | 45,923 | 43,619 | 43,619 | **0** | 247 | 1120 | 600 |

Total 141,701 LNS iterations / 1,800 s of wall time across three seeds; **0
gains**. All full logs are in `logs/lns_fast_s301.txt`,
`logs/lns_fast_s302.txt`, `logs/lns_exact_s303.txt` and concatenated in
`output.txt`.

## Scripts

- `z7core.py` — exact Z7^6 flattening, precomputed shifted-copy neighbor
  index tables, incremental occupancy counts, two independent exact verifiers
  (`verify_direct`, `verify_bitmask`). Copied from my Round-1 directory.
- `lns_exact_probe.py`, `probe_lns.py` — conflict-matrix builder, exact
  bitset branch-and-bound maximum independent set on a freed pool, and greedy
  fill helper. Copied from Round 1.
- `explore_start.py` — start stats, 1-for-2, random exact-MIS and kick probes
  (produces `explore_start_output.txt`).
- `lns_push.py` — multi-restart LNS driver with ball/random/local/slice moves,
  greedy and exact-MIS refill, immediate witness checkpointing and two-method
  verification (no gain triggered a write here).
- `probe_plateau.py` — 1-for-1 plateau random walk with periodic global
  1-for-2 scans (produces `plateau_output.txt`, partial due wrap-up).
- `probe_structured_r2.py` — runner for pair-fiber / blocker-group exact-MIS /
  full-slice probes; prepared but **not executed** before the wrap-up stop
  order.

## Falsifier

- Any verified 0-conflict set of `M >= 1121` integer points in Z7^6 (for M>=1198
  it also beats the certified baseline) refutes the negative claim "no
  improvement over 1120 found".
- Re-running `explore_start.py` or `lns_push.py` with the pinned interpreter
  should reproduce the captured zero-gain statistics and `best_M=1120`; a
  gain > 0 or failed exact verification contradicts the captured logs.
- `checks/verify_lower_and_quantum.py --witness` on the start witness
  reproduces `ok: true`, `beats_certified_baseline: false`.

## Closed-bucket check

Direct discrete lower-bound witness search only. No classical upper-bound
engine from Buckets 1–37 is proposed or used; the closed `POD1C`,
`T4-SHEARER-TC-1118`, and single-vertex `P3^boxtimes-d` local-field variance
lines are avoided. The M=1120 start witness is read-only input and no new record
is overclaimed.

## Blockers

None technical; wrap-up stop order arrived before `probe_structured_r2.py`
could be run. The negative result only covers the listed LNS/exact-MIS/plateau
neighborhoods, not global impossibility.
