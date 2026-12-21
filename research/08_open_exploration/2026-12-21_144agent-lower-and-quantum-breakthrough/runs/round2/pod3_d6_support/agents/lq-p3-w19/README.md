# lq-p3-w19 — Round-2 d=6 M=1120 support (port of exact exchange census)

**Agent:** `lq-p3-w19` (Pod 3, direct worker)
**Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`
**Timeline tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3,lq-reallocate`; **shared task:** `task-31`
**Round-2 scope:** write only under `runs/round2/pod3_d6_support/agents/lq-p3-w19/`.

## Mandatory reads completed

- `SYNC_01.md` orders **R2-1** (d6 M1120 → M≥1198, highest priority) and **R2-4** (Pod3 composition/blow-up reallocated to support discrete search).
- `runs/round2/pod3_d6_support/ROUND2_PROTOCOL.md`.

## Bottom line (honest status)

- **Best exactly verified size remains M = 1120** (the Round-2 base witness
  `common/base/witness_d6_M1120.json`, sha256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
- **No M > 1120 set was found and no new witness JSON was written.**
- The exact exchange census was completed for **|R| ≤ 3**:
  **max gain = 0** at every layer (r=1, r=2, r=3), zero positive-gain exchanges.
- The **|R| = 4** layer was only **partially screened** when Round-2 wrap-up
  arrived: Cases A (4-signatures) and B (contains a 3-signature) produced
  301,333 candidate R's with |P(R)|≥5, but the exact α branch-and-bound on those
  candidates and Case C (`R = S2 ∪ {x,y}`) screening were **not completed**.
  No r=4 gain conclusion is claimed.
- Coordinate fiber releases (2D/3D/4D), tabu walk, and the shared verifier run
  were **not performed** in Round 2 because search was stopped at wrap-up.
- No global optimality claim; exact statements apply only to the explicitly
  completed r≤3 enumeration.

## Base witness verification and boundary profile (`01_profile_d6.py`)

Output: `results_profile_d6.json`, log `log_01_profile_d6.txt`.

- Base: `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`;
  d=6, M=1120, all points distinct integers in `[0,6]^6`.
- Method (i) box/bitset (`|N[p] ∩ S| = 1` for every selected p, `N[p]` the
  closed `3^6` conflict box): **PASS**.
- Method (ii) direct pairwise cyclic Chebyshev (`min cyclic L∞ ≥ 2`): **PASS**,
  min pairwise cyclic Chebyshev distance = **2**.
- Conflict-count distribution over the 116,529 outside vertices:

| conflicts with seed | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| outside vertices | **0** | 238 | 1513 | 4625 | 10158 | 15156 | 19122 | 19910 | 16855 | 12353 | 7992 | 4506 | 2301 | 1052 | 461 | 186 | 58 | 32 | 9 | 2 |

- Addable vertices: **0**.
- Single-neighbour (private) vertices: **238**, supported on **234** distinct
  seed neighbours (four neighbours have two private vertices, the rest one).
- All four shared-neighbour private pairs **conflict** with each other, so no
  1-swap gain. (Same computation as r=1 below.)
- Distinct signature counts for small k: k=1: 234, k=2: 1364, k=3: 4176,
  k=4: 9442, k=5: 14531. Signature-group size distributions: k1 `{1:230,2:4}`,
  k2 `{1:1219,2:141,3:4}`, k3 `{1:3738,2:428,3:9,4:1}`,
  k4 `{1:8733,2:703,3:5,4:1}`, k5 `{1:13912,2:613,3:6}`.

## Exact exchange census |R| ≤ 3 (`02_exchange_r123_d6.py`)

Definitions: for `R ⊆ I` (seed ordinals), `P(R) = {v ∉ I : N_I(v) ⊆ R}`.
Any exchange removing `R` and adding `A ⊆ P(R)` has net gain
`|A| − |R| ≤ α(G[P(R)]) − |R|`. Exact α by bitset branch-and-bound on the
complement graph with greedy-coloring bound. Output:
`results_exchange_r123_d6.json`, log `log_02_exchange_r123_d6.txt`.

| layer | R's covered | candidates with pool > r | max gain | gain>0 |
|---|---:|---:|---:|---:|
| `|R|=1` | 1,120 (all) | 4 (pool sizes: 0×886, 1×230, 2×4) | 0 | 0 |
| `|R|=2` | 626,640 (all) | 1,025 with pool>2 | 0 | 0 |
| `|R|=3` | 233,527,840 total; complete coverage via Cases A+B | 51,318 with pool≥4 (pool hist: 4×41,531; 5×8,882; 6×860; 7×43; 9×2) | 0 | 0 |

For r=3, every R with α(P(R))≥4 must contain a signature of size ≥2 (three
seed bits contain at most three size-1 signatures). Cases covered exhaustively:
A = every 3-signature (4,176 masks); B = every 2-signature `{a,b}` union `{x}`
(1,364 masks × 1,118 x values, vectorized), candidate set deduplicated. All
51,318 candidates were solved exactly; no gain.

## |R| = 4 partial screening (`03_exchange_r4_d6.py`) — INCOMPLETE

Output: `results_exchange_r4_d6_partial.json`, log `log_03_exchange_r4_d6.txt`.
The process was stopped during Case C screening / before exact α; only these
counts are recorded:

- Case A: all 9,442 4-signatures enumerated; **1,605** had |P(R)|≥5 (1.343 s).
- Case B: all 4,664,592 pairs `S3 ∪ {x}` screened; after A+B the candidate set
  contained **301,333** R's with |P(R)|≥5 (6.347 s).
- Case C (`R = S2 ∪ {x,y}`) was not completed; the exact α branch-and-bound on
  the 301,333 A+B candidates was not run. **No r=4 gain or no-gain claim.**

## Not performed (stopped at Round-2 wrap-up)

- 2D/3D/4D coordinate fiber releases for d=6 (machinery port was planned from
  Round-1 `04_fiber_release.py` / `06_fiber4D.py` but not executed).
- Tabu/plateau walk for d=6.
- Shared verifier `checks/verify_lower_and_quantum.py --witness PATH` run on
  any candidate (no new candidate witness exists; the base witness was checked
  by the two independent methods here).

## Reproduction commands

```
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod3_d6_support/agents/lq-p3-w19
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_profile_d6.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_exchange_r123_d6.py
# r=4 script was stopped early; it would regenerate A/B then continue (slow):
# CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_exchange_r4_d6.py
```

## Files

- `README.md`, `submission.json`
- `d6lib.py` (shared helpers: base loading, signature groups cache, exact B&B,
  two-method verifier)
- `groups_le5.json` (cached signature groups k≤5; 8.3 MB; regenerated by
  `d6lib.build_groups`)
- `01_profile_d6.py`, `results_profile_d6.json`, `log_01_profile_d6.txt`
- `02_exchange_r123_d6.py`, `results_exchange_r123_d6.json`,
  `log_02_exchange_r123_d6.txt`
- `03_exchange_r4_d6.py`, `results_exchange_r4_d6_partial.json`,
  `log_03_exchange_r4_d6.txt`
- No new witness file: best verified M remains 1120.
