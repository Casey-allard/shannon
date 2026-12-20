# d=8 |H|=49 chiral quotients, functional coloring, 7D Möbius, Bethe/Shearer

Status: closed (partial scope completed).  This campaign completed a sampled
d=8 |H|=49 quotient attack and a verified M=9996 non-product d=8 witness.
The GPU functional-coloring track was not run because wick is strictly
CPU-only under `memory/STANDING_RULES.md` and no CPU adaptation was completed.
The 7D Möbius-wave and Bethe/Shearer pair-entropy tracks were not executed.

## Track A1. d=8 |H|=49 quotients (117,649 cosets)

Random subspace sampling produced 973 distinct valid full-support
2D subspaces after rejecting H∩B1!=0.  This is a sample, not an exhaustive
classification of all 2D subspaces.  Quotient degree range: min 5404,
median 6488, max 6560.

Top sampled classes (RREF rows; exact quotient degree):

| rank | degree | RREF basis |
|---:|---:|---|
| 1 | 5404 | [[1,2,0,0,0,5,6,6],[0,0,1,3,3,0,0,0]] |
| 2 | 5468 | [[1,0,2,0,0,1,0,0],[0,1,1,6,3,0,4,3]] |
| 3 | 5580 | [[1,0,2,0,0,0,0,1],[0,1,0,6,4,4,6,5]] |
| 4 | 5588 | [[1,0,4,2,6,6,2,0],[0,1,0,0,0,0,6,5]] |
| 5 | 5588 | [[1,1,0,3,1,4,5,2],[0,0,1,1,2,0,0,0]] |

Built quotients:

- degree 5404: edges 317,887,598; cold `coset_deep` 500 iterations, 10
  threads: **best weight 9996 = 204 cosets = M=9996**.
- degree 5580: edges 328,240,710; cold probe best **199 cosets = M=9751**
  (not unwrapped).
- Threshold notes: product benchmark 367×33=12111 =248 cosets would give
  12152; theta^8=12720.53 =260 cosets gives12740.  No quotient result is near
  these thresholds.

**Verified d=8 witness:** `checks/d8_top5404_M9996.txt`, 9996 points in C7^8,
independent pairwise check: 9996 unique, duplicates=0, conflicts=0.  Exact
up/down chiral concentration: **59.885424×** (weighted full-support metric).
An attempt to shift-lift the d7 M3325 witness into the degree-5580 quotient
accepted only126 cosets, so it was not polished.

The d=8 search was not run to the target and no new d=8 benchmark was reached.

## Track A2. d=8 7×-compressed functional coloring — not run

Wick is strictly CPU-only (standing rules).  The Stage-22 CUDA superfluid
engine was inspected but no CUDA job was launched.  No CPU adaptation was
completed.  Therefore no functional-coloring bound/witness is claimed.

## Track A3. d=7 7D chiral Möbius wave seeds — not run

The `v=[1,1,2,2,2,3,3]` d=7 quotient was not revisited with new 7D Möbius wave
initializations in this campaign.  No new d=7 witness is claimed.

## Track B. Bethe / Shearer pair-entropy — not run

The prior exact 2-site Kraft graph (35 states/93 pairs d=2; 2089/15225 d=3)
was not extended to a nonlinear Bethe/Shearer entropy or 7-ring consistency
optimization here.  No C5 or C7 calibration numbers are claimed from this
campaign beyond the prior linear p-LP result p=0.5.

## Files

- `search/sample_d8_h49.py` — random valid-subspace sampler and degree analysis
- `results/d8_h49_random_sample.json` — all 973 sampled classes and top list
- `checks/d8_top5404_M9996.txt` — verified 204-coset d=8 witness
- `checks/verify_packing.py`, `checks/chiral_metric.py` — independent checks
- `checks/verification_and_chirality.json` — receipts

## Follow-up round: Bethe entropy calibration attempt (Track B)

I tested the natural nonlinear Bethe entropy functional on the existing exact
35-state/93-pair d=2 Kraft graph:

`h_naive = H(site state) - (D/2) H(edge state)`, D=3^2-1=8.

On the true C5^2 optimum code `{(i,2i mod 5)}` (M=5, p=0.2) the calibration
gives H1=He=log5=1.609438 and **h_naive=-4.828314 < 0**.  The uniform
compatible-edge measure gives p=0.053763, H1=3.372092, He=4.532599,
h_naive=-14.758306.  Thus enforcing h_naive>=0 would exclude the true C5^2
optimum and collapse below 5, so this functional **fails the mandatory C5
calibration** and cannot be used to claim a C7 bound.  The Markov conditional
entropy He-H1 is 0 on the C5^2 optimum and 1.160508 for the uniform pair
measure; it is nonnegative automatically and hence gives no bound by itself.
7-ring cyclic marginal consistency and a revised entropy formulation remain
open.  Receipt: `checks/bethe_entropy_calibration_attempt.json`.

## Follow-up round: d=7 7D Möbius full-shell wave seeds

Generated phase-locked full-shell wave orderings on
\(\omega\in\{\pm1,\pm2,\pm3\}^7\) for the degree-2186
v=[1,1,2,2,2,3,3] quotient.  The three deterministic wave orderings yielded
greedy independent seeds of 284, 281 and 283 cosets; `coset_deep_warm`
improved them to 450, 443 and 432 cosets respectively.  A deeper warm run from
the best 450-coset state reached **452 cosets = M=3164**.  This is below the
prior non-product M=3325 (475 cosets) and far below the target 527 cosets.

The unwrapped witness passes: 3164 unique points, 0 duplicates, 0 conflicts.
Its exact chiral concentration is **19.868277×** (weighted full-support metric),
close to the 19.602670× signature of the prior M3325 d7 quotient witness.
Receipts: `checks/d7_wave_M3164.txt`, `checks/d7_wave_verification.json`.
This is a negative result for the Möbius-wave seed family, not a new record.

## Follow-up round: CPU 7×-compressed functional coloring

Built a CPU alternative `search/functional_cpu_search.cpp`: state assigns at
most one color c(u) in C7 to each base u in C7^7 (N_BASE=823543); selected d8
points are (u,c), adjacency in C7^8 is enforced exactly by 6560-neighbor
tightness arrays.  Starts from a d7 independent seed lifted as color 0 and runs
remove-one/random-greedy-refill local search.

From `seed_d7_3686.txt` (3686 base points): initial fill **8060**, then
20k×32 ->8234, 30k×32 from8234 ->8539, 60k×32 ->8767, 80k×32 ->8911,
100k×32 ->**9009**.  From the Stage22 d7 functional witness the corresponding
run reached8356 (worse).  The final 9009 witness was independently verified:
9009 unique points, 0 duplicates, 0 conflicts, and **9009 unique base fibers
(one color per fiber)**.  Chiral concentration 6.316918×.  This is a valid CPU
d=8 functional coloring, but below the 12111 product benchmark / 12740 theta
threshold.  No GPU was used.  Receipt: `checks/d8_func_cpu_M9009.txt`.
