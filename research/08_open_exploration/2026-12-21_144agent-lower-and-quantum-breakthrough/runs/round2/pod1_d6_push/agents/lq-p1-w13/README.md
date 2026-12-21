# lq-p1-w13 — Round 2: d=5 367→368 push (Pod 1, pod1_d6_push)

**Task:** dedicated d=5 `Z_7^5` push from read-only `seeds/d5_M367.txt` toward a
verified 0-conflict 368-point set. **M=368 beats the certified baseline
`3.2588407547461085`** (`368^(1/5)=3.259639438693`; `367^(1/5)=3.257865966784`).
Round-2 wrap-up signal arrived; searches were stopped and results finalized.

## Bottom line (honest)

| item | result |
|---|---|
| best verified M (d=5) | **367** (read-only seed; exact 0-conflict PASS) |
| verified M=368 (or larger) witness | **none** (`witness_files = []`) |
| seed maximal? | yes — 16,440 unoccupied vertices, min hit 1 |
| exhaustive free-release augmenting moves k=1,2,3,4 | **none** |
| PT best energy at M=368 (6 runs, ~24.7M proposals) | **1** conflicting pair (NOT independent, NOT a witness) |
| energy 0 ever reached | **no** |

Status: **numerical** (search attempt; exact seed verification and exact
exhaustive local-rigidity counts completed; no new record claimed). No proof
that M=368 is impossible.

## Exact facts on the read-only seed `seeds/d5_M367.txt`

SHA-256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`.

- M=367, 367 distinct points in `[0,6]^5`, **0 conflicting pairs**.
- Verified two independent exact ways: **Method A** Python big-integer bitmask
  + coordinatewise mod-7 torus translation test (all 242 nonzero offsets);
  **Method B** direct cyclic-coordinate pairwise Chebyshev test; plus Method C
  forbidden-hit conflict count = 0.
- **Maximal**: 16,440 unoccupied vertices, min hit 1. Unoccupied hit histogram:
  `{1:7, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68}`.
  Only 7 unoccupied vertices have hit=1 (unique conflicting seed point).

## Exhaustive `k → k+1` free-release search around the seed

For R ⊆ S (seed point positions, |R|=k): F(R) = { y unoccupied : W(y) ⊆ R },
where W(y)=B(y)∩S is the witness set of y. `(S\R) ∪ T` is independent iff
T⊆F(R) is independent in the C7^5 confusability graph; an augmenting move
needs an independent T of size ≥ k+1. Exhaustive results (exact bitset
branch-and-bound; no candidate found):

| k | candidates scanned | candidates with large enough F | augmenting move |
|---:|---|---:|---|
| 1 | 7 hit=1 vertices, 7 release groups (all size 1) | — | none (no 1→2) |
| 2 | all 21,528 pairs of the 208-point hit≤2 support | |F|≥3: **0** | none |
| 3 | 91,038 candidate triples | |F|≥4: **30** | none (no independent 4-set) |
| 4 | 712,769 candidate 4-sets | |F|≥5: **2,012** | none (no independent 5-set) |

k=3 candidates: all hit-3 witness keys, all hit-2 keys + any point, pairs from
hit-1 support + any point (complete because all hit1 groups are singletons).
k=4 candidates: all hit-4 keys; hit-3 key + any point; union of two hit-2 keys
(size-4, or size-3 + any point); hit-2 key + two hit-1-support points (complete
given key-size statistics: bucket1 7 singleton keys; bucket2 227 keys (223
size1, 4 size2); bucket3 1472 keys (1440 size1, 32 size2); bucket4 3085 keys
(3048 size1, 37 size2)).
Conclusion: no augmenting free-release move with symmetric difference ≤ 9
exists around this seed. (Not a proof for larger k.)

## PT / SA engine at d=5 (`pt5_engine.c`)

Specialized C engine for `Z_7^5` (N=16807, closed ball 243 precomputed in a
`16807×243` uint16 table; state = `M` points, `hit[v]`, energy E = conflicting
unordered pairs). Relocate delta: `delta E = (hit[y] - conflict(x,y)) -
(hit[x]-1)`. Kernels: **target** (sample y from fixed low-seed-hit pool, replace
a random occupied witness x∈B(y); or random occupied x if hit[y]=0),
**slide** (random occupied x, random nonzero offset in {-1,0,1}^5),
**random** (uniform random unoccupied y). Parallel tempering: R replicas on a
geometric temperature ladder; adjacent temperature labels swapped by the
Metropolis PT rule. Fixed M=368; initialization seed + one extra pool vertex
(cold half from the 7 hit=1 vertices, hot half from full pool).

### Captured runs (all fixed M=368; stopped at Round-2 wrap-up)

| tag | R | T range | poolH / pool | rng | last step | proposals | accepted | best E | E=0? |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|
| r2a | 64 | 0.05–2.0 | 3 / 1742 | 101 | 60,000 | 3,589,876 | 481,847 | **1** | no |
| r2b | 64 | 0.08–4.0 | 4 / 4864 | 202 | 40,000 | 2,487,399 | 588,544 | **1** | no |
| r2c | 48 | 0.04–1.2 | 3 / 1742 | 303 | 100,000 | 4,516,980 | 343,741 | **1** | no |
| r2d | 48 | 0.12–3.0 | 5 / 8545 | 404 | 60,000 | 2,827,670 | 616,422 | **1** | no |
| r2e | 32 | 0.06–1.0 | 2 / 238 | 505 | 320,000 | 7,596,824 | 448,272 | **1** | no |
| r2f | 64 | 0.10–2.5 | 3 / 1742 | 606 | 60,000 | 3,644,350 | 664,892 | **1** | no |

Total proposals ≈ 24,667,100; **no `FOUND_E0` line in any log**.
`r2f` used `--ptarget 0.5 --pslide 0.35`. Logs:
`output_pt_r2{a..f}_stdout.txt`, `output_pt_r2{a..f}_stderr.txt`.
Saved states `r2{a..f}_best_E1_step0.txt`: each M=368 with **exactly 1
conflicting pair** (seed + one added pool vertex); conflict counts and hashes in
`output_summary.json`. None is an independent set and none is a witness.

Note: the machine was heavily loaded during Round 2 (load average ~363 on 8
cores), so wall-clock throughput was far below CPU speed; runs were stopped
partway when the wrap-up signal arrived.

## Files

Scripts: `common5.py` (d5 coordinate/index/neighbour tables, three verifiers,
witness writer), `analyze5.py` (seed stats + 1→2 check), `augment_exact.py`
(exhaustive k=2,3), `augment_k4.py` (exhaustive k=4), `final_summary5.py`
(exact two-method seed verification + state conflict counts + run-log summary),
`pt5_engine.c` (C SA/PT engine; source only).

Captured outputs: `output.json`, `output_summary.json`,
`output_summary_stdout.txt`, `output_summary_stderr.txt`, `output_analyze5.txt`,
`output_analyze5.json`, `output_augment_exact.txt`, `output_augment_exact.json`,
`output_augment_k4.txt`, `output_augment_k4.json`,
`output_pt_r2{a..f}_{stdout,stderr}.txt`, `r2{a..f}_best_E1_step0.txt`.

No `witness_d5_M368*.json` exists (no zero-conflict candidate found).
No compiled binary or `__pycache__`/`.pyc` remains: `pt5_engine.c` is kept as
source; the temporary binary lived in `/tmp/lq-p1-w13-r2/` and was deleted.

## Reproduction

Prefix:
```
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
TMPDIR=/tmp/lq-p1-w13-r2 PYTHONDONTWRITEBYTECODE=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```
- `analyze5.py` (<1 s), `augment_exact.py` (~5 s), `augment_k4.py` (~46 s),
  `final_summary5.py` (<1 s).
- PT: `cc -O3 -march=native -o /tmp/lq-p1-w13-r2/pt5_engine pt5_engine.c -lm`,
  then e.g. `pt5_engine --seed <...>/seeds/d5_M367.txt --M 368 --R 64 --Tmin 0.05 --Tmax 2.0 --sweeps 1000000 --poolH 3 --tag r2a --outdir <abs dir> --rng 101 --loops 20000`.
  On E=0 it writes `*_FOUND_E0_*.txt` and prints `FOUND_E0`.

## Falsifier

"No verified d5 set of size ≥368 was found" is falsified by any explicit list
of ≥368 integer points in `[0,6]^5` passing both
`common5.verify_method_a_bitmask` and `common5.verify_method_b_fast` (or
`checks/verify_lower_and_quantum.py`); M=368 would immediately beat the
certified baseline. Local-rigidity claims are falsified by an independent set
of size 368 formed by removing k≤4 seed points and adding k+1 points.

## Closed-bucket check

Direct constructive lower-bound witness search in `Z_7^5`; no upper-bound
engine or spectral point is proposed, no closed bucket 1–37 is revived.
Closest diagnostics are Buckets 19 (2^d-cube parity) and 34 (hard-core /
high-fugacity) — not used as any upper-bound claim. Exact results are explicit
integer point sets / explicit exhaustive counts only.

## Blockers / remaining

No verified M=368. Seed is maximal and exhaustive k→k+1 found nothing for
k=1..4; short PT at M=368 kept best energy 1 and never hit E=0. Remaining:
longer multi-process PT with tuned ladder, or LNS with k≥5→k+1 exact MIS on
F(R); resources were constrained by heavy machine load and the Round-2 stop
signal.
