# lq-p3-w08 — Round-2 Pod3 d=6 support (LNS trajectory set B)

- Campaign/task: `2026-12-21_144agent-lower-and-quantum-breakthrough`, tree
  `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3,lq-reallocate`, shared task `task-31`.
- Scope: read `SYNC_01.md` R2-1/R2-4 and
  `runs/round2/pod3_d6_support/ROUND2_PROTOCOL.md`; write only under
  `runs/round2/pod3_d6_support/agents/lq-p3-w08/`.
- Starting point: verified Round-1 intermediate record
  `runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json`
  (`M=1120`, sha256 `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`).
  This base was re-verified by the shared verifier; report:
  `logs/shared_verifier_base_M1120.json` (`ok=true`, `passed=1`, `failed=0`).

## Status / best result

**Best M found: 1120 (unchanged from the base). No new intermediate record,
no baseline beat.** The certified-baseline threshold remains `M >= 1198`
(`M^(1/6) > 3.2588407547461085`).  The bounded Round-2 LNS trajectory B run
executed 812 iterations (seed 101, 15.0 s) and found no improvement over 1120.
No `M>1120` witness was produced, so none is claimed; `witnesses` in
`submission.json` is empty.  The search is a bounded stochastic run, not an
optimality proof.

## Algorithm (different from trajectory A)

Implemented in `lns_d6.py`; all runs use fixed NumPy RNG seeds and the pinned
interpreter.  Components required by the reallocation order:

1. **Large-neighborhood destroy (5..100 points).** `do_destroy` selects a
   subset of the current code of size `k` drawn uniformly from `[5,100]`
   (`--kscheme` also supports `log` and the cycle
   `5,8,12,16,20,28,36,48,64,80,100`).  Destroy methods are a mixed portfolio:
   `random`, cyclic `ball` (L∞ to a random code), `ball_l1`, 1-/2-/3-coordinate
   `slab` clusters, and Hamming clusters.  Spatial methods sort codes by cyclic
   distance to a random center with randomized tie-breaking.
2. **Multi-start greedy + degree-ordered refill.** After destroying `D`,
   free vertices are `cnt==0` (unblocked in the 3^6 closed-neighborhood
   conflict graph).  Refill orders free vertices by dynamic residual degree
   in the free-vertex graph (`deg_asc`, `deg_desc`) or uniformly at random
   (`random`); ties are broken by the fixed-seed RNG.  `--trials` runs
   multiple randomized degree-ordered refills from the same destroyed state
   and keeps the largest; `--seeds` gives independent global multi-starts.
   The free-graph degree is computed exactly by six cyclic `[1,1,1]`
   convolutions on the `Z_7^6` grid.
3. **Tabu / plateau walk.** Destroyed vertices are marked tabu for
   `--destroy-tabu 8` iterations so the destroy operator prefers fresh
   regions (penalty in spatial selection; eligible-first sampling for random
   destroy).  Equal-size candidates are accepted unconditionally (plateau
   moves); the trajectory keeps moving on the 1120-size plateau.
4. **Simulated-annealing acceptance.** Improving moves are accepted; worse
   moves are accepted with probability `exp(delta / T)`, with geometric
   cyclic cooling `T: 1.0 -> 0.05` over `--phase-iters 100`; phases reset the
   current state to the best found.  Drops below `best - 6` are rejected.
5. **Incremental exact conflict counts.** `cnt[x]` is the number of current
   codewords in the closed `3^6` neighborhood of `x` (729 vertices including
   `x`).  Adding/removing a codeword adds/subtracts 1 on exactly those 729
   entries using exact integer vector updates; independent invariant
   `cnt[x]==1` for all `x in S`; final nonzero state is compared against a
   full recomputation (`incremental_counts_match_at_end: true` in the run
   output).
6. **Verification on every new best.** `write_witness_and_verify` is called
   immediately whenever the best size increases. It checks (a) big-integer
   bitmask / closed `3^6` box test `N[x] ∩ S = {x}` for every center, and
   (b) an independent direct cyclic-coordinate Chebyshev pairwise loop, then
   saves a `WITNESS_FORMAT` `discrete_z7` JSON and runs the shared verifier
   `checks/verify_lower_and_quantum.py --witness PATH` capturing a report in
   `logs/`. Because no new best was found, this path did not fire.

## Executed run (bounded, saved)

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lns_d6.py \
  --seeds 101 --seconds 15 --trials 1 --phase-iters 100 --log-every 5 --verbose
```

- seed 101: `iters_done=812`, `best_M=1120`, `new_bests=0`, elapsed 15.02 s.
- Acceptance ledger: `plateau=284`, `improve=3`, `sa_accept_down=7`,
  `reject=518`; `incremental_counts_match_at_end=true`.
- Output: `lns_d6_output.json`; streaming event log:
  `logs/trajectory_seed101.jsonl`.

The script supports longer bounded runs and multiple seeds/trials:
`--seeds 101,202,303,404 --seconds 180 --trials 2` (the default CLI setup),
but per the Round-2 wrap-up order this run was stopped at 15 s / 812
iterations and no further long computation was started.

## Files and hashes

- `lns_d6.py` — algorithm/verifier script. sha256
  `999cd9a980af711819d9bf0749b9120b09d737f210f77f59cc9c3a00d1d26dee`.
- `lns_d6_output.json` — run parameters, seed summary, best M. sha256
  `c63cd814553a824453aa96c2a61a0ec21138293d28b96f9818cdce46a4e041f6`.
- `logs/trajectory_seed101.jsonl` — incremental trajectory log. sha256
  `7619f97d540b867e02d62076a3d90c08c49dc4003e9a23cc6c896e952192f481`.
- `logs/shared_verifier_base_M1120.json` — shared verifier report on the base
  witness.
- `submission.json`, `README.md`.

## Limitations / blockers

- No improvement over base M=1120 in the 812-iteration bounded run; threshold
  M>=1198 not approached.  No global optimality claim; no new witness.
- Only one seed and `--trials 1` were executed before the wrap-up; the code
  path for multi-trial refill and new-best verification is implemented but
  was not exercised by a new best.
- All searches stayed inside the allowed write scope; no git, no packages, no
  GPU, temp only in `/tmp`.
