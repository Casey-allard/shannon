# lq-p3-w19 — exact augmentation/exchange census from the d=5 M=367 seed

**Agent:** `lq-p3-w19` (Pod 3, direct worker)
**Timeline tree:** `tree-cf3b9aaf4be9b9c1`; **tasks:** `lq-pod3`; **shared task:** `task-24`
**Scope:** exact search for an independent set of size ≥368 in `C7^{⊠5}` near the
verified seed `seeds/d5_M367.txt`.

## Summary / bottom line

- **No baseline-beating witness was found.** Best exactly verified independent set
  remains the seed, `M = 367` in `d = 5`.
- **Seed verified exactly by two independent methods** (big-integer bitmask
  `S ∩ N[p] = {p}` for all `p`, and direct pairwise cyclic Chebyshev loop).
  Seed sha256: `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`.
- **No addable vertex; 7 single-neighbour vertices (not 8).** The task's "known
  claim" of 8 single-neighbour vertices is not reproduced: the exact count is
  **7**, each with a *distinct* unique seed neighbour. This was checked by both
  the conflict-count histogram and the signature-bitmask construction.
- **Exhaustive negative exchange census** for every removal set `R` with
  `|R| ≤ 4`: no `R` has an independent extension `A ⊆ P(R)` with `|A| > |R|`;
  max gain = 0 in all layers (1,2,3,4). (Detailed counts below.)
- **Exhaustive exact coordinate-fiber release** for all 2D (3,430), 3D (490),
  and 4D (35) coordinate fibers: `alpha(allowed) = |I ∩ fiber|` in every fiber,
  max gain = 0. The 4D results were independently cross-checked with
  SciPy/HiGHS MILP (`alpha_bnb = alpha_milp` on 35/35 fibers).
- **A short tabu-search smoke test** (2 restarts × 30 iterations, fixed RNG
  seeds) reached conflict energy best `E = 1`, never `E = 0`. This is a smoke
  test, not a serious global search.
- **Do not overclaim:** these exact censuses cover the specified local
  neighborhoods of this seed (all exchanges with |R|≤4 and all coordinate
  fibers of dimension 2–4). They do **not** prove `alpha(C7^{⊠5}) = 367` and
  do not rule out an M≥368 set far from this seed or requiring a larger
  coordinated rearrangement. No M≥368 witness was found, so no witness JSON was
  written and no baseline improvement is claimed.

## Inputs / prior reads completed

Read (whole files): `COMMON_BRIEF.md`, `TARGETS.md`, `WITNESS_FORMAT.md`,
`seeds/README.md`, `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
(all 287 lines, Buckets 1–37), and `runs/round1/pod3_blowup/POD3_PROTOCOL.md`.
Only `seeds/d5_M367.txt` was used as data; no other pod's Round-1 directory
was read, no git was used, no packages were installed.

## Environment / exact commands

Every Python invocation used:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

Python 3.15.0, numpy 2.5.4, scipy 1.18.1. No compiled binaries, no `__pycache__`,
no `.pyc`; temp file only in `/tmp`.

```
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w19
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_verify_and_profile.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_exact_exchange_123.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 03_exact_exchange_4.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 04_fiber_release.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 05_extract_witness.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 06_fiber4D.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 07_tabu_search.py --iters 30 --restarts 2 --mode tabu
```

## Verifier notes (important pitfalls handled)

1. **Box/bitmask independence test is not box disjointness.** In `C7^{⊠5}` an
   independent set means: for every selected `p`, the closed 3^5 conflict box
   `N[p] = {q : cyclic distance(p_i,q_i) ≤ 1 ∀i}` intersects the selected bitset
   `S` in exactly `{p}`: `S & N[p] == (1 << encode(p))`. Boxes of distinct
   selected points may overlap heavily (e.g. centres at cyclic distance 2).
   Method (i) uses exactly this test.
2. **Seed-ordinal vs vertex-encoded masks.** Conflict signatures are 367-bit
   masks indexed by seed ordinal, while fiber membership was initially built as
   a vertex-encoded 16807-bit mask. That bug produced a spurious gain=1
   candidate, which the two-method witness verifier correctly rejected
   (3 true conflicts with seed vertices outside the fiber). Both fiber scripts
   were fixed to build the seed-ordinal mask
   `sum(1 << seed_index[p] for p in fiber)`. All reported 04/06 numbers are from
   the corrected runs.

## Step 1 — seed verification and boundary profile (`01_verify_and_profile.py`)

Output: `results_profile.json`, log printed to stdout.

- `N = 7^5 = 16807`, `M = 367`, all points distinct integers in `[0,6]^5`.
- Method (i) big-int bitmask: PASS. Method (ii) direct pairwise cyclic check:
  PASS.
- Conflict-count distribution over the 16,440 vertices outside the seed
  (`#seed points conflicting with v`):

| conflicts with seed | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| outside vertices | **0** | **7** | 231 | 1504 | 3122 | 3681 | 3887 | 2787 | 948 | 205 | 68 |

  Sum = 16,440. Counts were cross-checked by direct box covering counts and by
  signature bit_count.
- Addable vertices: **0**.
- Single-neighbour (private) vertices: **7**, with unique-neighbour group sizes
  `[1,1,1,1,1,1,1]` (all distinct). Prompt claim of 8 is off by one.
- 2-conflict vertices: 231 vertices, 227 distinct signatures; 3-conflict: 1504 /
  1472; 4-conflict: 3122 / 3085; 5-conflict: 3681 / 3619.
- Consequence: no 1-addition and no 1-swap gain. The 7 private vertices do not
  share a neighbour, and no independent pair of them shares one either.

## Step 2 — exhaustive exchange for |R| ≤ 4 (`02`, `03`)

Definitions: for `R ⊆ I` (seed ordinals), `P(R) = {v ∉ I : N_I(v) ⊆ R}` is the
set of outside vertices that become addable after deleting `R`. Any exchange
removing `R` and adding `A ⊆ P(R)` has net gain `|A| − |R| ≤ alpha(G[P(R)]) − |R|`.
**alpha is exact** via branch-and-bound (complement graph, greedy-coloring bound).
The seed itself is independent, and re-adding removed seed vertices is never
needed for a net gain (if `A ∩ R ≠ ∅`, cancel them to get an exchange with
outside-only additions and the same net gain).

| layer | R's enumerated / candidates with pool>r | max `alpha(P(R))−|R|` | net gain>0 |
|---|---:|---:|---:|
| `|R|=1` | 367 (pool hist: 0×360, 1×7) | 0 | 0 |
| `|R|=2` | 67,161 (pool hist: 0×64,423, 1×2,683, 2×55) | 0 | 0 |
| `|R|=3` | 8,171,255; only 30 have pool>3, max pool 5 | 0 | 0 |
| `|R|=4` | 2,012 candidate R with pool≥5 (exact pool sizes 5×1880, 6×117, 7×14, 8×1) | 0 | 0 |

`|R|=4` candidates were generated exhaustively without scanning all C(367,4):
- Case A: every 4-signature (3,085 R's; 98 with pool≥5);
- Case B: every 3-signature `S3 ∪ {x}` (535,808 pairs; 1,978 with pool≥5);
- Case C: every 2-signature `S2 ∪ {x,y}` (15,079,610 pairs screened via NumPy
  count tables; 4,742 qualifying, deduplicated total 2,012 candidates).
Gain histogram over the 2,012 exact α values: `-3: 790, -2: 1089, -1: 128, 0: 5`.
So even neutral-to-optimal 4-for-4 exchanges exist (5 of them) but none yields 368.

## Step 3 — exhaustive exact coordinate-fiber release (`04`, `05`, `06`)

For a coordinate fiber `X` (a sub-box fixing some coordinates), delete the seed
points in `X` and keep the seed outside fixed. Allowed vertices are
`{v ∈ X : N_I(v) ⊆ I ∩ X}`. Solving exact MIS inside `X` gives the best
independent set reachable by modifying only `X`; `gain = alpha(allowed) − |I ∩ X|`.

| fiber dimension k | # fibers | exact `alpha` hist vs removed hist | max gain | gain>0 |
|---:|---:|---|---:|---:|
| 2 (fix 3 coords) | 3,430 | identical: removed/alpha {0:402,1:2398,2:619,3:10,4:1} | 0 | 0 |
| 3 (fix 2 coords) | 490 | identical: {4:3,5:3,6:41,7:198,8:200,9:40,10:4,11:1} | 0 | 0 |
| 4 (fix 1 coord) | 35 | identical per fiber (removed 48..56; allowed pools 90..165) | 0 | 0 |

For k=4, every fiber was solved by the exact complement-graph B&B and
independently cross-checked with `scipy.optimize.milp` (HiGHS):
`alpha_bnb = alpha_milp = n_seed_removed` on all 35 fibers (status optimal).
Largest B&B time was 9.589 s (`j=2,c=1`, alpha 52); total 4D wall 19.6 s.

Files: `results_fiber_release.json` (k=2,3 histograms), `results_fiber2D.json`
(k=2 witness-extraction check), `results_fiber4D.json` (per-fiber rows incl.
both alpha methods), logs.

## Step 4 — local-search smoke test (`07_tabu_search.py`) — NOT exhaustive

Fixed-size-368 swap tabu minimizing conflict edges with exact per-iteration
`ΔE = deg(u) − A[u,w] − deg(w)` updates and tabu tenure 5..15.
RNG seeds fixed: master `20261221`, run seeds `12345, 12346`; starts are
seed + boundary vertices of conflict count 1 (`(4,3,2,5,4)`, `(5,2,1,5,4)`).
Result (`results_tabu.json`, 2 runs × 30 iterations): initial E=1, best E=1,
final E=6 and 2, never E=0; no witness. A 6-step feasible 367 plateau walk also
found no addable vertex. These are smoke tests only; a serious run was stopped
for Round-1 wrap-up and is not claimed as evidence of global non-existence.

## Exact verifier for any future candidate

The two-method checker is `verify_two_methods` in `05_extract_witness.py` /
`07_tabu_search.py`:
(i) `S & N[p] == {p}` for all p using Python big-int bitsets;
(ii) independent O(M^2) direct cyclic Chebyshev loop requiring min pairwise
cyclic distance ≥2. Both must pass, plus distinctness and `[0,6]^5` bounds.

## Files

- `01_verify_and_profile.py`, `results_profile.json`
- `02_exact_exchange_123.py`, `results_exchange_123.json`, `log_02_exchange_123.txt`
- `03_exact_exchange_4.py`, `results_exchange_4.json`, `log_03_exchange_4.txt`
- `04_fiber_release.py`, `results_fiber_release.json`, `log_04_fiber_release.txt`
- `05_extract_witness.py`, `results_fiber2D.json`, `log_05_witness.txt`,
  `witness_verification_log.txt`
- `06_fiber4D.py`, `results_fiber4D.json`, `log_06_fiber4D.txt`
- `07_tabu_search.py`, `results_tabu.json`, `log_07_tabu_smoke.txt`
- `results_census_summary.json`, `README.md`, `submission.json`
- **No witness JSON**: no M≥368 candidate was found or claimed.
