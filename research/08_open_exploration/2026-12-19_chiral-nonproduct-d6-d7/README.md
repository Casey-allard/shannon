# Non-product chiral packing assault at d=6 and d=7

| Field | Value |
| :--- | :--- |
| Status | closed (search completed; no new d6/d7 record) |
| Started | 2026-12-19 |
| Question | Can true non-product chiral seeds or full-support quotients break M=1109 at d=6 and M=3686 at d=7? |
| Builds on | Stage-12 seed packings and quotient code, `2026-12-19_a41-1-bispectrum-c7pow5` chirality observations |
| Assumption it breaks | Whether 1D/2D quotient and chiral-wave seed sweeps can escape the decoupled 6D/7D product basins |

## Outcome

**No new full-space d=6 or d=7 record was found.**  The verified champions remain
**1109 at d=6** and **3686 at d=7**.  No new d=6 or d=7 packing improves the
Cycle-24-A d=700 composition lower bound.

We did, however, improve the best d=6 `|H|=7` 1D-quotient solution from 156 to
**157 cosets = M=1099** by warm-starting the Stage-12 ILS from the old 156-coset
solution (v=[1,2,2,2,3,3]).  The unwrapped 1099 witness passes an independent
pairwise verifier and is highly chiral (17.72×).  It is still below seed1109.

## d=6 results

### 27-class |H|=7 full-support 1D-subgroup sweep

All 27 `D_7 wr S_6`-inequivalent full-support 1D generators were regenerated
with the Stage-12 `a2_engine` quotient builder and searched with the Stage-12
`coset_fast` ILS (2000 iterations, 4 threads).  The sweep is in
`results/d6_1d_sweep.json`.

- Best cold quotient in this sweep: **M=1071 = 153 cosets** at
  v=[1,1,1,1,2,2], quotient degree `deg_sp=712`; decoded and independently
  verified in `checks/d6_sweep1071_M1071.txt`.
- v=[1,1,1,2,2,3] gave M=1064 (matching the stated cold 1064 datum); other
  low-degree v gave 1057 etc.  Lower minimal quotient degree did not maximize M.
- The previous best v=[1,2,2,2,3,3] (156 cosets, M=1092) gave only 1036 from
  the cold random seeds in this short sweep, confirming the ILS seed variance.

### Warm-start quotient push

Using the stored 156-coset coset-index solution as a warm start for the
`coset_deep` ILS on the same 16807-vertex quotient graph produced
**157 cosets = M=1099** in 1.3 s.  Further parallel warm runs (8 seeds; 8000
iterations; and 8 seeds × 50000 iterations) stayed at 157.  CP-SAT with the
1099 warm hint, 120 s and 10 workers, returned FEASIBLE 1099, bound 2352.

- `checks/d6_warm157_M1099.txt` — unwrapped full C7^6 witness
- independent check: M=1099, 1099 unique points, **0 conflicts** (`checks/packing_and_chiral_verification.json`)
- up/down chiral concentration: **17.724531×** (vs 7.488555× for seed1109)

### Full-space direct local search from the champions

A C++ engine (`search/local_search.cpp`) built the 117,649-vertex d=6 strong-product
adjacency (728 non-self neighbours) and ran randomized 1→k greedy swaps, neutral
1→1 drift, 2-removal greedy moves, and ruin-and-recreate kicks.

| start | method | best M |
|---|---|---:|
| seed_d6_1109 | 5M iterations ×32 threads, 1→k + neutral | 1109 |
| seed_d6_1109 | + ruin-and-recreate kicks (3M iterations) | 1109 |
| alternate d6 M1109 seed | 2M iterations | 1109 |
| decoded quotient M1064 | 3M iterations | 1101 |
| new quotient M1099 | 5M iterations | 1099 |
| seed_d6_1109 | 2-removal (2,≥3) pass, 2M | 1109 |

An early d=6 run printed 1112, but the independent verifier found 3 conflicts;
a trial-revert state bug was fixed and no invalid witness is claimed.  The
rejected candidate was never used.

## d=7 results

- Direct d=7 local search from seed_d7_3686 (823,543 vertices, degree 2186,
  2M iterations ×32 threads) returned only **3686**.  `seed_d7_3686` passes the
  standalone verifier: 3686 unique points, 0 conflicts.
- Warm-start quotient search on the prior `|H|=49` (16807-vertex) quotient from
  its stored M=3479 witness (71 cosets) stayed at **3479** (8 further seeds via
  coset_deep_warm, 3000 iterations each).
- No `|H|=7` (117,649-coset) d=7 quotient search was completed in this campaign,
  and no 7D chiral Möbius seed was constructed; thus the requested d=7 chiral
  branch remains **untested**, not ruled out.

## Exact chiral concentration (reproduces the quoted ratios)

For each full-support unsigned frequency profile (2^d Fourier modes, or 2^{d-1}
sign-pair classes), define `max_power / mean_power`, then average over profiles
weighted by profile total power.  This is the quantity that gives exactly the
quoted d=4..7 values.  Receipts: `checks/chiral_metric.py`,
`checks/packing_and_chiral_verification.json`.

| packing | M | d | chiral concentration |
|---|---:|---:|---:|
| seed_d4_108 | 108 | 4 | **5.429312×** |
| seed_d5_367 | 367 | 5 | **8.439288×** |
| seed_d6_1109 | 1109 | 6 | **7.488555×** |
| seed_d7_3686 | 3686 | 7 | **13.767472×** |
| d6 cold sweep v=[1,1,1,1,2,2] | 1071 | 6 | 15.136415× |
| d6 new quotient 157 cosets | 1099 | 6 | **17.724531×** |
| d6 old quotient 156 cosets | 1092 | 6 | 17.722473× |
| d7 old k2 quotient | 3479 | 7 | 53.972816× |

The new 157-coset d=6 quotient witness is strongly chiral but does not beat the
full-space champion 1109.  Its size and chirality are recorded, not promoted.

## Verification

All reported witnesses pass `checks/verify_packing.py` with an exact pairwise
check over all unordered pairs, duplicate detection, coordinate range check:
every listed packing has conflicts=0 and duplicates=0.  The verifier and
receipts use only the recorded coordinates, not the producing search code.

Files:
- `results/d6_1d_sweep.json` — all 27 d6 1D quotient scores
- `checks/d6_warm157_M1099.txt` — newly found 157-coset/unwrapped witness
- `checks/d6_sweep1071_M1071.txt` — cold sweep best witness
- `checks/packing_and_chiral_verification.json` — exact pairwise + chirality receipts
- `search/local_search.cpp`, `search/coset_deep_warm.cpp`, `search/solve_mwis_warm.py` — search engines

## Verdict

The classical direct/local-search route did not break 1109 or 3686 in this
campaign.  The d=6 quotient improved only from 156 to 157 cosets (M=1099),
which is below 1109; no d=7 quotient/chiral improvement was found.  The next
useful move is not more of the same local search: it is constructing and testing
the explicit 7D chiral Möbius seeds / `|H|=7` d=7 quotients that this campaign
did not reach, plus a genuinely different global seed family for d=6.
