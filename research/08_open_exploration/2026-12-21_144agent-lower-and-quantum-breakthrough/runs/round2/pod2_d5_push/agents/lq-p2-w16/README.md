# lq-p2-w16 — Round 2: from-scratch randomized MIS search in C7^⊠5 (target M=368)

**Status: numerical. NO M>=368 witness found. Best from-scratch exact-verified M=331. Seed-basin search from 367 stayed at 367.**

- Graph: Cayley graph on `Z_7^5` (16,807 vertices) with connection `B\{0} = {-1,0,1}^5\{0}` (degree 242).
- Target: independent set size >= **368** from seed `seeds/d5_M367.txt` (seed 367 root `3.2578659668` < certified baseline; M=368 gives root 3.2596394387 and beats baseline).
- Exact verified results: from-scratch best `M=331` (`runs/s2_order0.txt`), root `3.1912850577`, `beats_certified_baseline=false`; seed control `M=367` verified, root `3.2578659668`, below threshold. Neither is a new record; no witness >=368 exists here.

## Method (C++ `d5_ils.cpp`, compiled locally then binary deleted)
- Implicit Cayley adjacency of degree 242 built from digit-wise offsets.
- Randomized greedy with ordering modes: 0 random, 1 lex, 2 reverse, 3 linear-form `a·x mod 7`, 4 weighted linear form, 5 random tie-break. Only order 0 was run before hard stop.
- ARW-style iterated local search: `tight[v]` = number of S-neighbours; free insertions (`tight==0`), plateau 1-1 swaps on `tight==1` vertices, and ruin-and-recreate kicks (remove random 2..~12% of S, randomized refill). Started either from a fresh random greedy (mode 0) or loaded from the seed file (mode 1).
- Seed analysis `analyze_seed.py`/`moves_analysis.py`: tight distribution and exhaustive r=1,2 removal-refill counts.

## Captured outputs (logs in `runs/`, summary in `outputs_summary.json`)
From-scratch 45 s runs (order 0, random seed per run):
| run | greedy | best | swaps |
|---|---:|---:|---:|
| s1 | 244 | 328 | 1,594,808 |
| s2 | 238 | **331** | 1,659,475 |
| s3 | 238 | 329 | 1,645,605 |
| s4 | 242 | 326 | 1,525,430 |
| s5 | 248 | 329 | 1,600,716 |
| s6 | 242 | 330 | 1,588,710 |

Other from-scratch tests: 8 s -> best 326; 30 s -> best 326. From-scratch size distribution: 326,326,326,328,329,329,330,331.

Seed-basin runs (`runs/seed_test.log`, `runs/seed_test2.log`):
- `loaded 367 -> size 367`, `l0=0 l1=7`, 25 s each, 773,575 / 750,281 swaps, **best 367** both.
- `l0=0`: seed is maximal (no free vertex to add directly).
- Tight distribution among non-S vertices: `1:7, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68`.
- Coordinate slice counts balanced: each coord slice 48..56.
- Exhaustive 1-removal: max 1 free vertex (need >=2 to augment). Exhaustive 2-removal over all 367 choose 2 pairs: max 2 free vertices (need >=3); no pair has >=3; distribution capped5 `0:64423, 1:2683, 2:55`.
- Random r=3 sampling (200k triples): max 4 free vertices (need >=4 mutually non-adjacent). Follow-up check crashed on a script bug (`triple_aug.py`) before confirming; NOT a witness. r>=3 LNS around seed is therefore untested/unexcluded.

## Verification
`verify_r2.py` (env: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_r2.py`) via shared `tools/pod2_exact.py verify_discrete`:
- `runs/s2_order0.txt` -> 331 points, `ok=true`, methods `['kdtree','pair','bitset']`, bound `{M:331,d:5,root_float:3.191285057675361,threshold_d:368,meets_threshold:false}`.
- `seed_d5_M367.txt` -> 367 points, `ok=true`, methods `['kdtree','pair','bitset']`, bound `{M:367,d:5,root_float:3.257865966783516,threshold_d:368,meets_threshold:false}`.
- Full captured output in `verification_r2.json`.

No M>=368 candidate existed, so `checks/verify_lower_and_quantum.py --witness` and WITNESS_FORMAT JSON/sha256 were not emitted.

## Files
- `d5_ils.cpp` (source only; compiled binary `d5_ils_tmp` deleted at hard stop), `analyze_seed.py`, `moves_analysis.py`, `triple_aug.py` (incomplete bug), `verify_r2.py`.
- `seed_d5_M367.txt` (read-only copy of seed), `runs/*.log`, `runs/*.txt`, `verification_r2.json`, `outputs_summary.json`, `submission.json`.

## Honest blockers / limits
- From-scratch ARW only reaches ~326-331 in 45 s; far below 367. Seed 367 is outside this from-scratch basin.
- Only random ordering (order 0) was exercised; other implemented orderings untested.
- No exact optimality proof; 368 not found, not disproved. Seed r>=3 large-neighbourhood search remains the main cheap untested route.
- `triple_aug.py` contains a bug (`chosen+...` on a list) and was not completed before the hard stop.
