# lq-p2-w03 — Round 2: d=5 quotient-coset search (k=1 lines, k=2 random subspaces)

## Task (lead lq-pod2, task-30, R2-2/R2-3)
Direct discrete Z7^5 search targeting M=368 (any M>=368 beats the certified baseline
3.2588407547461085; 368^(1/5)=3.259639438693). Torus/lattice/Bragg route closed by the
rounding lemma (M_torus(d)=alpha(C7^boxtimes d)).

## Result — NO HIT (no M>=368 witness)
No zero-conflict d=5 code of size >=368 was found. No witness was emitted, so no
pod2_exact/verify_lower_and_quantum witness verification was applicable.

### (a) k=2 random / GL-based sampling of 2-dim subspaces H <= F7^5
- Sampled 8,737 distinct RREF 2-dim subspaces, of which **6,000 valid** (H ∩ B = {0}, B={-1,0,1}^5).
- Quotient G = F7^5/H = F7^3 (N=343), connection F = pi(B)\\{0} (|F| histogram in `results_summary.json`/`k2_sample_20261221.json`, range 122..228 for the sampled valid H).
- Greedy MIS (8 random orders per H): histogram |I| = {3:184, 4:674, 5:1754, 6:3356, 7:32}; **best |I| = 7** (M=49*7=343 <368). Target |I|>=8 -> M=392 was NOT reached.
- Best H: RREF rows [[1,0,6,4,6],[0,1,5,4,4]], pivots [0,1], |F|=202 (see json `best`).

### (b) All 2,801 projective order-7 lines H=<v> in F7^5
- Valid (H∩B={0}): **2,680**; invalid 121 (matches expectation 2801-121=2680).
- Degree/|F| histogram (F=pi(B)\\{0} in quotient G=F7^4, N=2401):
  `188:40, 206:120, 218:160, 224:120, 226:80, 230:240, 234:160, 236:160, 238:160, 240:80, 242:1360` (mean 234.66).
- Greedy MIS (3 random orders per line) histogram |I|:
  `26:1, 27:23, 28:13, 29:3, 31:2, 32:21, 33:133, 34:464, 35:917, 36:752, 37:283, 38:60, 39:8`.
  **Best greedy |I| = 39** (M=7*39=273); target |I|>=53 -> M=371 NOT reached; vartheta cap |I|<=57.
- Top greedy lines: e.g. `[0,1,0,4,3]` |F|=206 |I|=39; `[1,6,0,6,2]`, `[1,6,2,6,0]`, `[1,6,5,0,1]` |F|=218 |I|=39 (full list in `k1_fast.json`).
- Smallest |F| lines (40 lines with |F|=188) had greedy |I| 26-29.
- ILS test on two smallest-|F| lines (`ils_small_result.json`): greedy 28/27 -> ILS 32 (8 s each), still far below 53.
- (c) Exact alpha on top lines and full |F|/alpha stats for all 2680 lines: NOT completed before the lead's hard stop; greedy stats are reported above. ILS/SA/MILP strengthening of top lines would be the continuation.

## Method / scripts
Exact linear algebra over F7 (no floating point in any construction):
- `d5q.py` — B={-1,0,1}^5 mod 7 (243 vectors, `B5_SET`), projective lines (`all_lines`: 2801), `line_valid` (H∩B={0} iff no nonzero multiple in B; 2680), RREF/quotient projection `quotient_map(P: F7^5 -> F7^5/H)` and connection set `quotient_F(P)`.
- `k2lib.py` — vectorized `valid_H2(u,w)` (all 48 nonzero combos of the 2-dim subspace checked against B).
- `d5qfast.py` — `shift_tables_fast` / `shift_tables_digit` (Cayley-graph neighbor index tables for F), `greedy_mis_fast` (random-order greedy MIS), `ils_mis` (destroy+repair ILS; fixed membership/forbidden mask bug).
- `k2_sample.py` — GL-based random 2-dim subspace sampling + quotient MIS. Outputs `k2_sample_20261221.json`, `k2_progress.json`, log `k2_sample.log`.
- `k1_fast.py` — exhaustive scan of the 2680 valid lines with 3-trial greedy MIS. Outputs `k1_fast.json`, log `k1_fast.log`.
- `ils_small.py` — ILS on lines with smallest |F|; output `ils_small_result.json`.
- `k1_stats.py` (superseded slower first version), `results_summary.json` (compact machine-readable summary).

## Exact commands
From this directory, env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1`, Python `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`:
- `python3 -B -W error -u k2_sample.py 6000 20261221 8`  (6000 valid random 2-dim subspaces; ~388 s)
- `python3 -B -W error -u k1_fast.py 3`  (all 2801 lines / 2680 valid, 3 greedy trials; ~382 s)
- `python3 -B -W error -u ils_small.py 8 2`  (2 smallest-|F| lines, 8 s ILS each)

## Captured outputs
`k1_fast.log` (final histograms + DONE elapsed 381.6), `k1_fast.json` (all 2680 rows),
`k2_sample.log`, `k2_sample_20261221.json`, `k2_progress.json`, `ils_small_result.json`,
`results_summary.json`.

## Status
**killed** (computational negative: no M>=368 witness in the assigned k=1/k=2 quotient
searches; greedy/ILS far from the |I|>=53 and |I|>=8 targets; exact-alpha continuation
not run before hard stop). No valid witness to verify.
