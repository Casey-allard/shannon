# lq-p2-w19 — Subgroup-quotient discrete codes Z_7^12 / H (Pod 2, Round 1)

**Assignment:** distinct worker `lq-p2-w19`; pod `pod2_torus_highd`; tree
`tree-cf3b9aaf4be9b9c1`; tasks `lq-pod2`; shared task `task-23`.
**No record claimed.** Best exact verified subgroup-quotient code in d=12 is
`M = 1,275,015` (rate `3.2269552376182156`), below the certified-baseline
threshold `M >= 1,434,689` (short by 159,674 points, 88.87% of threshold).

## Method

Quotient construction: `H` a k-dim F_7-subspace of F_7^12, `G = F_7^12/H`,
`F = pi({-1,0,1}^12)`. A union of cosets `C = union_{r in I}(r+H)` is
zero-conflict iff `H cap B = {0}` and `I` is independent in the Cayley graph
on `G` with forbidden difference set `F`. `|C| = |I| * 7^k`.

- `scripts/common.py`: exact RREF mod 7, canonical quotient representatives on
  non-pivot columns, cube mapping (all 3^12 = 531,441 vectors), FFT spectrum /
  Hoffman ratio bound, greedy, exact conflict counter.
- `scripts/explore1.py`, `explore2.py`: random-subspace `|F|` scan + greedy +
  Hoffman bound for d=12, k=5 and k=6 (`results/explore1.json`,
  `results/explore2.json`).
- `scripts/local_search.py`: ILS / plateau swap tabu local search for maximum
  independent sets in `G` (maintained conflict-count array via cyclic rolls).
- `scripts/screen_small.py`: small-quotient screens; exhaustive enumeration of
  all 400 1-dim subspaces for d=4, k=1 (`results/screen_d4_k1_exh1.json`).
- `scripts/scan_minF.py`: large random H scans selecting minimum `|F|` valid H,
  then local search (`results/scan_d*_k*.json`).
- `scripts/exact_clique.py`: exact Tomita-style bitset max-clique B&B;
  confirmed `alpha = 7` (not 8) for the best d=5,k=2 H (15.2 s).
- `scripts/build_final.py`: builds and exactly verifies the final d=12 coset
  certificate `witness_d12_coset_M1275015.json`; writes
  `results/final_verification.json`.

## Captured key outputs (exact)

| object | result |
|---|---|
| d=12, k=5 random valid H | 10/12 valid; `|F|` 330,668..414,746 of N=823,543 (density 0.40..0.50); greedy `|I|`=19..22; ILS best `|I|`=32 (M=537,824); target `|I|`>=86 |
| d=12, k=5 Hoffman ratio bound | 45,269..98,152 (vacuous vs target 86; FFT spectrum `lambda_min` ~ -2.3e4..-5.2e4) |
| d=12, k=6 random H | 10/80 valid; `|F|` 115,992..117,384 of N=117,649 (density 0.988..0.996); complement `< 1,700`; greedy `|I|`<=2; target `|I|`>=13 |
| d=4, k=1 exhaustive (all 400 H, 360 valid) | best heuristic `alpha`=15 -> M=105; theta bound allows <=17 |
| d=5, k=2 (6000 sampled H, 4143 valid) | min `|F|`=122; best `alpha`=7 -> M=343 (exact alpha=7 on best H) |
| d=5, k=1 (3000 sampled) | min `|F|`=188; best `alpha`=33 -> M=231 |
| d=6, k=2 (4000 sampled) | min `|F|`=368; best `alpha`=20 -> M=980 (40,000-iter ILS did not exceed 20) |
| d=7, k=3 (3000 sampled) | min `|F|`=834; best `alpha`=10 -> M=3430 |
| d=8, k=4 (4000 sampled) | min `|F|`=1880; best `alpha`=4 -> M=9604 |
| best nontrivial d=12 quotient | block split 4+8: `H = span([1,1,1,2,0^8])`, `I = I4 x D8` (15 x 12143 = 182,145 cosets), `M = 1,275,015` |

## Final exact certificate (d=12, k=1, M=1,275,015)

`witness_d12_coset_M1275015.json` (sha256
`212a9aa85e7e3df005ad477ad72c08de842b3f3ae2ba9e3b0c6e1aa164a6d313`).
Certificate construction: `H = <[1,1,1,2,0,0,0,0,0,0,0,0]>`; `I4` (15 indices in
`Z_7^4/<h>`) from the exhaustive d=4 screen; `D8` = the 12,143-point d=8 record
code from the read-only campaign seed `seeds/d8_M12143.txt`
(sha256 `79e5decb5fe82755...`). `C = union_{i in I}(i+H)`, `|I|=15*12143=182,145`,
`|C|=182,145*7=1,275,015`.

Exact verification (`results/final_verification.json`, all `ok: true`):
- `H cap B = {0}`: all 531,441 cube vectors mapped; exactly 1 maps to class 0.
- `|F12| = 478,952` equals predicted `73*3^8 - 1 = 478,952`; exact membership
  factorization `F12 = (F4_full x B8) \ {(0,0)}` checked over all 3^12 cube vectors.
- `I4`: 0 conflicts among all pairs. `D8`: 0 conflicts among all 73,720,153
  unordered pairs (exact integer cyclic L_inf test).
- Product independence: pair count identity
  `15*C(12143,2) + C(15,2)*12143^2 = C(182145,2)` exact; any distinct pair has
  difference `(a,b)` with `a not in F4` (if `a!=0`) or `b not in B8` (if `a=0`).
- Exact rational bound: `Fraction(1275015) > Fraction("3.2588407547461085")**12`
  is `False`; `M < 1,434,689`; root `3.2269552376182156 < 3.2588407547461085`.

Explicit point materialization (1,275,015 x 12 integers) was omitted to avoid a
>100 MB file; verification is exact over the compressed product structure.
A trivial k=0 product of the read-only d8 seed (12,143) and d5 seed (367) gives
1,352,762 (also below threshold), and d8 x d4 seed gives 1,311,444; neither is
a quotient code and neither beats the threshold.

## Honest obstruction / status

- No subgroup-quotient code in Z_7^12 beating M=1,434,689 was found in the
  bounded search. Best direct k=5 found `|I|`=32 vs required 86; k=6 complement
  is too small for `|I|`=13; k=4 direct (N=5,764,801, target 598) was not
  exhaustively searched (memory/time), only block products were used.
- These are heuristic ceilings, **not** a proof that quotient codes cannot
  reach the threshold.
- No closed upper-bound bucket is revived; this is a constructive lower-bound
  search only.

## Repro commands (from this agent directory)

```
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
       OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/explore1.py
$PY -B -W error scripts/explore2.py
$PY -B -W error scripts/screen_small.py 4 1 1000 500 2 exhaustive1
$PY -B -W error scripts/scan_minF.py 5 2 6000 40 400 2
$PY -B -W error scripts/scan_minF.py 6 2 4000 25 500 2
$PY -B -W error scripts/scan_minF.py 7 3 3000 25 500 2
$PY -B -W error scripts/scan_minF.py 5 1 3000 25 1500 2
$PY -B -W error scripts/build_final.py
```
