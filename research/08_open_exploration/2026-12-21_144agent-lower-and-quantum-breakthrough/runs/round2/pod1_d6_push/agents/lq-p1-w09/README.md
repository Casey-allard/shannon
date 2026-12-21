# lq-p1-w09 — Round 2 (pod1_d6_push) d=6 LNS push

Owner: `lq-p1-w09`. All Round-2 writes are inside this directory. No git, no
subagents, no package installs. Pinned Python:
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Honest result

**Best verified M remains the starting intermediate record M = 1120. No
M > 1120 witness was found before the Round-2 wrap-up stop order.**

- Start: `../../START_d6_M1120.json` (M=1120, SHA-256
  `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
  Its 1120 points were re-read and exact re-verified on load; canonical points
  SHA-256 `19df6ed70adddaea52c4ec6375d16634f441a573ed0b442565efdc17519274a5`
  (`output/start_verification.txt`, `output/start_M1120.txt`).
- M=1120 is the **starting intermediate record only**. It does NOT beat the
  certified baseline `3.2588407547461085`; at d=6 the least integer needed is
  **M >= 1198**. No baseline-improvement claim is made.
- No new witness JSON (`witness_d6_M>1120*.json`) exists in this Round-2
  directory; `output/candidates/` was never created because no improvement
  occurred.

## What was done in Round 2

### 1. Exact ball-exchange local optimality of M=1120 (`ball_exact2.py`)

For every non-member vertex v of Z_7^6 whose blocker set
`R = B(v) = {r in S : v in N[r]}` has size 1..8 (87,577 vertices total), we
removed R from the M=1120 set and computed `alpha(free(R))` **exactly** by
bitset branch-and-bound on the unlocked vertices. For all 87,577 targets:
`alpha(free(R)) - |R| <= 0`, so **no single-ball exchange with blocker count
<= 8 can improve M=1120**. This is a finite exact negative obstruction around
M=1120 only, not a global upper bound on alpha(C7^boxtimes 6).

Captured outputs: `output/ball_exact2_c1_8.log` (progress log) and
`output/ball_exact2_1_8.txt`:

```
M0=1120 cmin=1 cmax=8 targets=87577
DONE tested=87577 maxgain=0 gains=0 time=94.5
```

### 2. Upgraded LNS engine built and benchmarked (`lns2.py`, `run_lns2.sh`)

`lns2.py` upgrades the Round-1 LNS for the M=1120 start:

- precomputed 729-neighbour closed-neighbourhood table `NB[v]` (343 MB; built
  once in 17.27 s and cached for workers in /tmp, cache files removed at
  wrap-up), fast incremental blocker counts, membership bit array and O(1)
  set insert/delete;
- move families: `ball(v)` (remove blockers of a low-blocker vertex),
  `multiball` (union of blockers of 2-4 vertices), random-k removal,
  spatial cluster kick (S points within cyclic L_inf radius 1/2/3 of v),
  1D coordinate-layer and 2D slice-cell kicks;
- refill: randomised greedy with multiple restarts plus exact bitset
  branch-and-bound MIS for small free sets (incumbent = greedy result);
- acceptance: improvements, sideways moves, optional simulated-annealing
  worsening moves; stagnation kicks; periodic cooperative sync that scans
  `output/candidates/` for a higher-M candidate saved by a sibling worker and
  restarts from it;
- every new best is exact-verified with two methods and saved immediately via
  `util_round2.save_candidate` as raw coordinates, WITNESS_FORMAT JSON,
  `.sha256` sidecar and a shared Pod-6 verifier log. None was triggered
  because no improvement was found.

Short development benchmarks only were run (see
`output/development_benchmarks.txt`): ~109 it/s for greedy-only ball profile,
~94 it/s for ball with exact_limit=32, ~62 it/s for greedy mixed profile.
All returned best_M=1120. The planned multi-restart 7-worker long batch was
**not launched** because the lead's Round-2 wrap-up order ("STOP launching
new searches immediately") arrived before launch.

## Files

- `common.py` — exact two-method discrete verifier (big-int bitmask + direct
  cyclic/Chebyshev) and witness writer, local copy with pod label
  `pod1_d6_push`.
- `util_round2.py` — atomic candidate raw-file write, witness JSON + `.sha256`
  sidecar + shared Pod-6 verifier invocation.
- `ball_exact2.py` — exact single-ball exchange search around M=1120.
- `lns2.py`, `run_lns2.sh` — upgraded multi-restart/structured-kick LNS engine
  (scripts ready to run, not launched long in this window).
- `output/start_M1120.txt`, `output/start_verification.txt`.
- `output/ball_exact2_c1_8.log`, `output/ball_exact2_1_8.txt`.
- `output/development_benchmarks.txt`.
- `submission.json`, `README.md`.

## Falsifier

- Any claimed improvement would be falsified by a conflicting pair, duplicate
  or out-of-range coordinate in its explicit points; no improvement witness is
  claimed here.
- The exact ball-exchange negative result is falsified by exhibiting one of
  the 87,577 non-member vertices v (blocker count <= 8) and a verified
  independent set of size `|B(v)| + 1` in the unlocked free set. Re-run:
  `... /opt/homebrew/opt/python@3.15/bin/python3 -B -W error ball_exact2.py 8 1`.
- Any baseline-improvement claim at d=6 is falsified by the exact integer
  inequality `M < 3.2588407547461085^6` (M >= 1198 required); M=1120 < 1198.

## Closed-bucket check

Constructive discrete lower-bound witness search only; no classical
upper-bound engine, no Bucket 1-37 proposal, no `POD1C`,
`T4-SHEARER-TC-1118`, or single-vertex `P3^d` variance floor. The exact
ball-exchange result is a finite local obstruction for the M=1120 code, not
a global upper bound.
