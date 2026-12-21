# lq-p2-w16 — Subgroup-quotient discrete codes Z_7^9 / H (target M >= 41455)

**Status: computer-assisted exact arithmetic, finite-level witness only. NO record.**
Best exact verified: **d=9, M=28126** = 82 cosets x |H|=343, rate `28126^(1/9) = 3.1213705627`
< certified baseline `3.2588407547461085` (threshold M >= 41455).

## Correct formulation used
`C = union_{r in I} (r + H)`, `H <= F_7^d`, `dim H = k`, `B = {-1,0,1}^d` (full 3^d cube).
C is zero-conflict in `C_7^{boxtimes d}` iff
1. `H intersect B = {0}` (exact check by enumerating all `7^k - 1` nonzero linear combos), and
2. `I` is independent in `Cay(G, F\\{0})`, `G = F_7^d/H ~= F_7^{d-k}`, `F = {b + H : b in B}` (computed by projecting all `3^9 = 19683` cube vectors through a systematic parity-check matrix `P`).
Then `|C| = |I| * 7^k`.

## Best verified witness
- `H` (span of 3 chained sparse rows; RREF):
  `[[1,0,0,4,6,0,0,0,0],[0,1,0,2,5,0,0,0,0],[0,0,1,4,4,0,0,0,0]]`
  equivalently rows `[2,1,1,0,0,0,0,0,0]`, `[0,2,1,1,0,0,0,0,0]`, `[0,0,2,1,1,0,0,0,0]`.
  Valid: `H intersect {-1,0,1}^9 = {0}`.
- `k=3`, `|H|=343`, `m=6`, `N_G = 7^6 = 117649`, **`|F| = 3969`, degree = 3968**.
- `I`: 82 coset indices in `F_7^6` found by randomized greedy (6 restarts: sizes 81,82,80,81,81,79).
- `M = 82 * 343 = 28126` (unique points).
- Files:
  - `witness_d9_chain_k3_M28126_v1.json` (WITNESS_FORMAT `discrete_z7`, sha256 `1c10913fd7b1352c6cc7b6ebe16327607e51c278bc5660b51f6928edfd73acfd`)
  - `coset_cert_d9_chain_k3_M28126_v1.json` (compressed certificate: H basis, pivots, P, I list, F size, bound)
  - `verification_d9_chain_k3_M28126_v1.json` (captured verifier output)

## Exact verification (captured)
Command: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error finalize.py`
Result via shared `tools/pod2_exact.py verify_witness_file`:
```
ok: true, n: 28126, d: 9
kdtree: ok, conflicting_pairs: 0
bitset: ok, extra_hits: 0
methods_passed: [kdtree, bitset]
bound: {M:28126, d:9, beats_certified_baseline: false, root_float: 3.121370562663971, threshold_d: 41455, meets_threshold: false}
```
Also exact algebraic: all `7^3` elements of H hit for each rep, 28126 distinct points; pairwise coset differences avoid F
checked exactly in `finalize.py`; cross-check independent set verified in `search_util.Cayley.check_independent`.
`checks/verify_lower_and_quantum.py --witness` was not required for this witness (M < 41455, no record).

## Exploration summary (captured in `outputs_summary.json`)
- Random H in d=9, `|F|` (N=7^{9-k}):
  - k=1: 40/40 valid, |F| 19575..19683 (mean 19678.2), N=5764801
  - k=2: 40/40 valid, |F| 17955..19683 (mean 19466.45), N=823543
  - k=3: 40/40 valid, |F| 15811..19305 (mean 18276.4), N=117649
  - k=4: 53/80 valid, |F| 9709..13303 (mean 11803), N=16807
- Counting cap: `H intersect B={0}` forces the `2^9=512` subset sums of the `9` parity-check columns to be distinct in `G=Z_7^{9-k}`, so `512 <= 7^{9-k}` => `k <= 5`. k=5 has G=F_7^4=2401 and F from 19683 cube vectors is nearly all of G (alpha ~1 => M=16807 < target).
- Structured H with overlapping/chained sparse generators drastically shrinks |F|:
  - k=1 `(2,1,0^7)`: |F|=15309, but F = F_7 x B_7 (complete factor => blow-up, alpha = alpha(C7^7)=3686)
  - k=2 disjoint `(211)+(211)`: 14283; overlap `(211)+(0211)`: 9963
  - k=3 blocks `(211)^3`: 12167; overlap-1 chain: 10935; **overlap-2 chain (used): 3969**; `(21110)+(021110)+(0021110)`: 7641
  - k=3 `(2111)`-chain: 13005
- Block-product alphas (heuristics, exact where noted):
  - b=3,k=1 exact via scipy HiGHS MILP: alpha=4 for |F|=23,25,27; alpha=3 for |F|=21.
  - b=4,k=1: 400 projective candidates (322 valid); greedy alpha max 14, ARW local-search lb max 15 (need 17 for (4,4,1) k=2 product or 18 for (4,3,2) k=1 product -> not reached).
  - b=4,k=2: exhaustive 14406 RREF candidates (6000 valid), greedy alpha max 2, |F| min 41.
  - b=5,k=1: greedy max 39, ARW lb max 47, |F| min 207 (need ~55 for k=1 product).
  - b=6,k=1: ARW lb max 148, |F| min 621 (need 180 for (6,1)+(3,0) product).
  - Best structured k=3 chain graph (N=117649, |F|=3969, target 121 cosets): greedy 82. ARW/tabu ILS on this 117649-vertex graph was NOT completed before hard stop; this is the main unfinished lead, not a disproof.

## Commands (all with CUDA_VISIBLE_DEVICES="" and /opt/homebrew/opt/python@3.15/bin/python3 -B -W error)
- `explore_stats.py` — random/structured H |F| statistics (`outputs_summary.json` holds captured values).
- `block_alpha.py`, `compute_blocks.py`, `block_search.py`, `eval_blocks.py`, `ils.py`, `test_ils.py`, `test_b6.py` — block graph exact/greedy/ARW studies.
- `minF.py` — structured H |F| comparison; discovered overlap-2 chain |F|=3969.
- `quick_chain.py` — builds F_chain.npy and runs greedy -> best_I_chain.npy (82).
- `finalize.py` — expands witness, writes cert, runs shared verifier, writes verification JSON.

## Honest conclusion / blockers
No witness with M >= 41455 was found; best exact verified M = 28126 (below threshold and below existing d=8 record in rate). The k=3 chain quotient (|F|=3969) remains viable for a real ILS/tabu run: greedy is 82 vs 121 needed. No numerical heuristic is reported as certified; all claimed points were verified exactly by two methods.
