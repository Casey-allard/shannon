# p4-w13 — d=6 local-search improvement attempt from M=1109 + exact witness verification

## Bottom line

| quantity | value |
|---|---:|
| staged seed `seed_d6_1109.txt` | **M=1109**, d=6, zero conflicts, rate `3.217278013254208` |
| best verified witness in this directory | **M=1118**, d=6, **zero conflicts**, rate **`3.2216149645731527`** |
| is the best verified M ≥ 1110? | **yes** (1118) |
| exact conflict count of the best witness | **0** (both exact bitmask and independent pairwise cross-check; 624,403 pairs checked) |
| own stochastic local search from M=1109 | best **1109**, **no improvement**; honest numerical/structural negative, **not** an upper bound |
| status of the verified-witness claim | `computer-assisted (exact arithmetic)` |

The M=1118 witness is **not** a new record produced by this worker's search. It is a
pre-existing repository record from Stage 25, extracted read-only from
`research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json`
(and the identical `d6_sprint25_champion.json` vertex set), and independently
verified here with a standalone exact verifier. A second, distinct Stage 25 M=1118
witness (`d6_cycle2_champion.json`) is also independently verified. The staged
M=1109 seed is verified to be in a different basin (only 12 of its vertices occur
in the M=1118 chiral witness).

**No asymptotic upper bound or asymptotic lower bound is claimed.** The M=1118
verification is a finite d=6 lower-bound witness statement only. The failure of
our fixed-budget local search from M=1109 is a numerical/structural negative, not
a proof that 1110 is unreachable.

## What is exactly verified

All independence checks use exact integer arithmetic only; no floating point is
used in any conflict decision.

* `seed_d6_1109.txt`: 1109 parsed = 1109 unique, 0 duplicates, 0 out-of-range,
  614,386 unordered pairs checked, **0 conflicting pairs**, sha256
  `57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714`.
* `stage25_d6_1118_chiral_witness.txt` (canonical sorted extraction of
  `d6_chiral_1118_champion.json` `vertices`): 1118 unique, 0 duplicates,
  0 out-of-range, 624,403 pairs checked, **0 conflicting pairs**, sha256
  `ebe49c42936d07f0c1c94033232f80f1f445960cb7f046fba81491a480e36681`
  (source JSON sha256
  `0bbc6ad02148589e198b0d58ecbaa5912d73daea84aa07d16ff46ed20020d8f8`).
* `stage25_d6_1118_cycle2_witness.txt` (canonical sorted extraction of
  `d6_cycle2_champion.json` top-level `vertices`): 1118 unique, 0 duplicates,
  0 out-of-range, 624,403 pairs checked, **0 conflicting pairs**, sha256
  `c676ce023cdf561e0d3ed8fcc51e5823288f6924a154235307d71f1385347b48`
  (source JSON sha256
  `5122a7ccf92bd873cd13ceb0fb5fdcf7339000a77d865259f623650f94e4a885`).
  The two M=1118 vertex sets intersect in 718 vertices and are distinct.
* `witness_d6_best.txt` is the canonical overall-best witness (M=1118); its
  sha256 equals the chiral M=1118 witness sha256 above.
* `verify_witness.py` (standalone, inside this directory, stdlib + numpy only)
  recomputes all of the above; its captured output is `verify_output.json`.

Verifier methods: (i) exact Python big-int bitmask test, for each vertex `u`
intersecting the six masks `B[j][u_j-1] | B[j][u_j] | B[j][u_j+1]` minus `u`;
(ii) an independent chunked numpy pairwise test over all unordered pairs with
exact modular differences. Both methods agree with 0 conflicts on every file.

## Own stochastic local search from M=1109 (the assigned attempt)

The search is seeded only from `seed_d6_1109.txt` (verified M=1109), uses exact
integer conflict-count updates `C[u] = #selected vertices within Chebyshev
distance ≤ 1 in every coordinate` over all `7^6 = 117,649` vertices, and runs
with fixed deterministic RNG seeds and fixed iteration budgets.

### Penalized simulated annealing (single-site Metropolis)

State is an arbitrary subset `S` of `Z_7^6`; energy
`E(S) = -|S| + lambda * K(S)`, where `K(S)` is the exact number of conflicting
selected pairs. A random vertex is proposed; adding/removing it gives exact
energy deltas from `C[u]`; acceptance is Metropolis with geometric cooling
`T0 -> T1`.

Eight runs (`8 x 500,000 = 4,000,000` proposals total, wall total ≈3.47 s):

| lambda | T0 | T1 | RNG seed | accepted moves | best feasible M | final size / K |
|---:|---:|---:|---:|---:|---:|---:|
| 1.00 | 0.30 | 0.02 | 101 | 3028 | 1109 | 1157 / 200 |
| 1.25 | 0.40 | 0.03 | 202 | 2740 | 1109 | 1101 / 227 |
| 1.25 | 0.15 | 0.01 | 303 | 550 | 1109 | 1141 / 37 |
| 1.50 | 0.80 | 0.03 | 404 | 6890 | 1109 | 1039 / 762 |
| 1.50 | 0.40 | 0.02 | 505 | 1686 | 1109 | 1061 / 80 |
| 1.75 | 0.80 | 0.03 | 606 | 5417 | 1109 | 960 / 491 |
| 2.00 | 0.80 | 0.03 | 707 | 4505 | 1109 | 918 / 366 |
| 1.25 | 0.40 | 0.03 | 808 | 2678 | 1109 | 1075 / 182 |

**No run found a feasible independent set of size >1109.** Median ≈1.10M
proposals/s.

### Feasible large-neighborhood search (remove-k / exact-or-greedy repair)

Maintains a feasible independent set. Each iteration removes `k` uniformly
random selected vertices (`k` mixture: 1–3 with prob 0.60, 4–8 with prob 0.30,
9–15 with prob 0.10), collects every newly free vertex in the union of the `3^6`
closed neighborhoods, then repairs:
if the candidate pool has `≤16` vertices it solves the candidate induced
conflict graph's maximum independent set **exactly** by branch-and-bound
(`candidate_mis`, exact modular integer conflicts); otherwise it uses
randomized greedy repair. A move is accepted iff the new size is `>=` the old
size (hill/plateau walk); otherwise the removal/addition is reverted exactly.

Three independent RNG seeds, `3 x 20,000 = 60,000` iterations total
(wall total ≈13.79 s):

| RNG seed | exact-repair iters | greedy-repair iters | accepted | improving moves | max candidate pool | final M | best M |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 11001 | 19,536 | 464 | 19,975 | 0 | 24 | 1109 | 1109 |
| 11002 | 19,566 | 434 | 19,979 | 0 | 24 | 1109 | 1109 |
| 11003 | 19,503 | 497 | 19,960 | 0 | 25 | 1109 | 1109 |

Every run ended with exact-state integrity (`C[v]=1` for every selected vertex,
no free vertices), at M=1109. **No improving move was found in 60,000 LNS
iterations.**

### Exact local-rigidity diagnostics for the M=1109 seed

* **Exhaustive k=1 removal over all 1109 selected vertices** (exact candidate
  MIS): candidate-pool size distribution `{1: 491, 2: 616, 3: 2}`, exact
  candidate independence number distribution `{1: 1109}`. No single-vertex
  removal allows a size-increasing repair; 618 vertices allow only same-size
  plateau swaps at best.
* **Sampled k-removal exact candidate-MIS checks** (100 trials each, fixed RNG
  seed 909): for `k = 2, 3, 4, 6, 8, 10`, the maximum exact candidate `alpha`
  equals `k` exactly; maximum candidate pools are 5, 6, 9, 12, 15, 19, and the
  number of trials with `alpha > k` is **0** in every case. Thus no augmenting
  destroy was found in these exact small neighborhoods.

### Extra probe from the verified M=1118 witness

To test whether the stronger verified basin improves further, the same engines
were also run starting from `stage25_d6_1118_chiral_witness.txt`: 2 SA runs of
300,000 proposals and 2 LNS runs of 10,000 iterations each. Best remained
**1118**; no improvement over 1118 was found. This is again a bounded numerical
negative, not an upper bound.

## Related prior art (read-only repository, no other pod directories read)

* `research/04_specialized_attacks/stage25_theta_c7/CORE_THEORY_MAP.md` records
  the Stage 25 d=6 general record `M=1118` (`+9` over `Pow6Lower.lean`'s 1109)
  with files `primal/d6_chiral_1118_champion.json`,
  `primal/d6_cycle2_champion.json`, `primal/d6_sprint25_champion.json`.
* This worker's independent exact verifier confirms the M=1118 coordinates;
  it did not modify or rely on any Stage 25 search code, and did not read
  other pods' directories.
* The M=1109 seed's apparent local rigidity is consistent with the prior
  Stage-12/C++ local search report (5M iterations × 32 threads, no improvement
  past 1109) in `research/08_open_exploration/2026-12-19_chiral-nonproduct-d6-d7/`.

## Files and commands

Run from this directory (`p4-w13/`):

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt   # full run ≈23 s; JSON stdout
cp captured_output.txt output.json
python3 -B -W error verify_witness.py > verify_output.json
```

Files:
* `script.py` — deterministic-seed search + exact verification + JSON output.
* `output.json`, `captured_output.txt` — identical JSON artifacts from the run
  above (sha256 `3674e3c409ef32fc287938e43386ebc2dbfd87bdc12926580bff46abc53a713e`
  at capture time; runtime fields are wall-clock measurements).
* `verify_witness.py`, `verify_output.json` — standalone exact verifier and its
  captured results.
* `seed_d6_1109.txt` — copy of staged seed, sha256 `57cf...e714`.
* `stage25_d6_1118_chiral_witness.txt`, `stage25_d6_1118_cycle2_witness.txt` —
  canonical coordinate extractions of the two pre-existing Stage 25 witnesses.
* `witness_d6_best.txt` — canonical best verified witness (M=1118, same content
  as the chiral 1118 witness).
* `submission.json` — evidence-contract metadata.

## Falsifiers

* Any pair of coordinates in `witness_d6_best.txt` whose six modular differences
  all lie in `{0,1,6} mod 7`, or a duplicate/out-of-range line, refutes the
  zero-conflict M=1118 witness claim. Re-running `verify_witness.py` alone
  checks this.
* Re-running `script.py` recomputes the same fixed-budget search output; a
  feasible M≥1110 witness saved by that script would refute the negative
  search report (it did not occur in this capture).

## Killed / not claimed

* No asymptotic upper bound, no asymptotic lower bound, no corridor move.
* No new record: the best witness (1118) is pre-existing Stage 25 data that was
  independently verified here; the own-search result from M=1109 is 1109.
* The search negative from M=1109 is not a proof that 1110 is impossible.
