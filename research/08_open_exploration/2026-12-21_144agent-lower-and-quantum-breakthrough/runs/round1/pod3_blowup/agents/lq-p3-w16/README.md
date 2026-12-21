# lq-p3-w16 — continuous-torus lattice / box-packing engine (Pod 3, Round 1)

**Tree** `tree-cf3b9aaf4be9b9c1`; **tasks** `lq-pod3` / `task-24`; **agent** `lq-p3-w16` (Pod 3, no subagents).
**Status:** `computer-assisted (exact arithmetic)` — exact rational torus witnesses and
exact `Z_7` discrete lifts constructed and verified; **no certified baseline improvement**
found in the denominator-2 HNF lattice family or the seed-derived torus packings.

All Python was run with the pinned environment:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

## 1. Valid exact construction

Torus `T^d = (R / (7/2) Z)^d`, distance `d_inf^cyc(x,y) = max_i min(|x_i-y_i|, 7/2-|x_i-y_i|)`.

Take `L' subset Z^d` full-rank with `7 Z^d subset L'` and with the **box-avoidance**
property: every nonzero `v in L'` has some coordinate `v_i mod 7 not in {0,1,6}`
(equivalently `v mod 7` lies outside `{0,+-1}^d`). Then

* `C = L' / 7Z^d <= F_7^d` is an `F_7`-linear code of size `M = [L':7Z^d] = 7^d/det(L')`,
* the centers `{ v/2 mod 7/2 : v in L' }` are `M` distinct rational points in `[0,7/2)^d`,
* for distinct `v,w in L'`, `delta=v-w` has a coordinate with `delta_i mod 7 not in {0,1,6}`,
  so that coordinate has cyclic distance `(1/2) min(delta_i mod 7, 7-(delta_i mod 7)) >= 1`.

Writing `H` (`r x d`) for a parity-check matrix of `C` with columns `h_1,...,h_d in F_7^r`,
`C = ker(H)` and box-avoidance is equivalent to the columns being **dissociated**:
all `2^d` subset sums of `h_1,...,h_d` are distinct (a nonzero signed column relation
is exactly a nonzero `x in {0,+-1}^d` with `Hx=0`). If `rank(H)=r` then `k=d-r`,
`M=7^k`. The lattice is `L' = {v in Z^d : H v = 0 mod 7}`; `torus_engine.py` builds a
full-rank integer basis and its row HNF (`det = 7^r`).

**Discrete lift.** `x -> floor(2x)` returns the codeword `v in Z_7^d`; `C` is an
independent set in `C_7^{boxtimes d}` because every nonzero difference has a coordinate
with cyclic distance `>= 2`. The written discrete witnesses are exactly these codewords.

## 2. Result: maximal denominator-2 HNF lattice codes, d = 4..10

`search_dissociated.py` / `torus_engine.py` (stored columns re-verified exactly by
enumerating all `2^d` subset sums and all `7^k` codewords).

| d | r = d-k | k | M = 7^k | det(L') = 7^r | beats baseline? | seed M | baseline min M |
|---:|---:|---:|---:|---:|:---:|---:|---:|
| 4 | 2 | 2 | 49 | 49 | no | 108 | 113 |
| 5 | 2 | 3 | 343 | 49 | no | 367 | 368 |
| 6 | 3 | 3 | 343 | 343 | no | 1,118 | 1,198 |
| 7 | 3 | 4 | 2,401 | 343 | no | 3,686 | 3,904 |
| 8 | 4 | 4 | 2,401 | 2,401 | no | 12,143 | 12,721 |
| 9 | 4 | 5 | 16,807 | 2,401 | no | — | 41,455 |
| 10 | 4 | 6 | 117,649 | 2,401 | no | — | 135,093 |

Exact baseline test used: `M * 10^(16d) > 32588407547461085^d` (equiv.
`Fraction(M) > Fraction('3.2588407547461085')**d`). No lattice code above beats the
baseline; at d = 4..8 the seed records dominate (108, 367, 1118, 3686, 12143), while
d = 9,10 have no seed and 16807 / 117649 are below their thresholds.

Why these are the maximum sizes in the family `L' superset 7Z^d` with denominator 2:

* d=4: `k<=2` since `r=1` would need 4 dissociated vectors in `F_7^1`, but `2^4=16>7`.
* d=5: `k<=3` since `r=1` would need `2^5=32>7`.
* d=6: `k<=3` since `k=4 => r=2` would need 6 dissociated vectors in `F_7^2`, `2^6=64>49`.
* d=7: `k<=4` since `k=5 => r=2` would need 7 in `F_7^2`, `2^7=128>49`.
* d=8: `k=4` achieved. `k=5` would require `r=3` and give a discrete independent set of
  size `7^5=16807` in `C_7^{boxtimes 8}`, hence (Lovasz theta multiplicativity)
  `16807 <= vartheta(C_7)^8`. Numerically/exactly `vartheta^8 ≈ 14682.9 < 16807`
  (display value only; the mathematical input is the proved `alpha(G^{boxtimes d}) <=
  vartheta(G)^d`). So `k=5` is impossible.
* d=9: `r=3` would need 9 in `F_7^3`, but `2^9=512>343=7^3`; so `k<=5`; achieved.
* d=10: `r=3` would need `2^10=1024>343`; so `k<=6`; achieved.

The stored columns and HNF matrices are in `results.json` (`lattice_codes`).

## 3. Seed-derived exact rational torus witnesses

For each seed `d4..d8` (read-only `seeds/d*_M*.txt`, parsed ignoring blanks/`#`),
three `continuous_torus` witnesses are written:

1. `v1`: exact map `x -> x/2` (all coordinates in `{0,1/2,1,3/2,2,5/2,3}`).
2. `v2`: translation by `((i+1)/4)_{i=0..d-1}` (torus translation, isometry).
3. `v3`: coordinate reversal + sign flips at odd coordinates + translation by
   `((i+2)/5)_i` (torus isometry).

Translations/permutations/sign flips preserve cyclic `L_inf` distance exactly. Every
variant is written as a separate `continuous_torus` JSON with string coordinates only
and is verified by the exact integer LCM-scaled pairwise check (`torus_engine.py`), plus
full `fractions.Fraction` pairwise checks for the small dimensions. Sizes stay
`108, 367, 1118, 3686, 12143`, hence never beat the baseline (they equal the seed
records).

## 4. Exact verification summary

* **Discrete lattice witnesses:** (i) `discrete_pairwise_bigint` (big-integer coordinate
  bitsets, shared-verifier method) and (ii) `discrete_pairwise_direct` (independent
  cyclic Chebyshev loop, exact int64 numpy) for `M <= 30000` (all lattice witnesses
  d=4..9); d=10 (`M=117649`) is certified by the algebraic codeword check below.
* **Algebraic certificate (all d=4..10):** all `M-1` nonzero codewords enumerated and
  each has a coordinate outside `{0,1,6}`; and all `2^d` subset sums of parity-check
  columns are distinct. Both were checked exactly. For a codeword `v`, the torus
  distance claim is equivalent to `d_cyc7(v_i) >= 2` for some coordinate (exact integer
  reformulation of the Fraction definition).
* **Torus witnesses:** exact `fractions.Fraction` pairwise check for small `M`
  (d=4,5,6 and all seed variants up to the pair budget), exact LCM-scaled integer
  pairwise check for `M <= 20000` (includes d=7,8,9), and for d=10 `M=117649` the
  algebraic codeword/edge-difference certificate plus exact Fraction sample.
  No floating-point value enters any verdict.
* All seed files were independently re-verified: 0 conflicts by both methods.

## 5. Negative / denominator-refinement notes (honest scope)

* The primary requested family is `L' subset Z^d` containing `7Z^d` (denominator 2).
  Its maximal sizes are the table above; none exceeds the seeds or the baseline.
* We additionally analyzed lattices of denominator `2m` (`Lambda = M/(2m)`,
  `7m Z^d subset M`). For `m=2` the subgroup is `A_2 x A_7 <= F_2^d x F_7^d`; sizes are
  `2^a 7^b`. Within `(threshold, vartheta^d]` the only arithmetic candidates are
  `(d=5, 392)`, `(d=9, 43904)`, `(d=10, 153664)`. For d=5 the candidate 392 was
  **exhaustively ruled out** over all 140,050 2-dim subspaces of `F_7^5` and all 155
  3-dim subspaces of `F_2^5` (`denominator4_d5_output.txt`; script
  `denominator4_search.py`). The d=9/10 candidates were not found and were not
  exhaustively ruled out. This is recorded as an exploratory negative result, not a
  theorem about all rational lattices.
* **No baseline-beating packing was produced by this agent**; no closed-bucket upper
  bound is touched (this is a constructive lower-bound engine).

## 6. Files and reproduction

| file | purpose |
|---|---|
| `torus_engine.py` | exact engine: HNF lattice construction, codeword/subset-sum checks, rational torus pair checks, witness writer; run it to regenerate every JSON and `results.json` |
| `search_dissociated.py` | deterministic randomized greedy search for dissociated columns; `--rediscover` reruns search |
| `denominator4_search.py` | exhaustive d=5 denominator-4 (m=2) candidate check (negative) |
| `results.json` | complete machine-readable output: seeds, lattice algebra, hashes, baseline certificates, best per d |
| `search_dissociated_results.json` | exact verification of all stored columns (all subset sums distinct, ranks) |
| `engine_run.log` | captured stdout of the exact engine run |
| `submission.json` | evidence-contract manifest for this agent |
| `lq-p3-w16-discrete_z7-d*-M*-v1.json` | discrete `Z_7` lattice witnesses (d=4..10) |
| `lq-p3-w16-continuous_torus-d*-M*-v1.json` | exact rational torus lattice witnesses (d=4..10) |
| `lq-p3-w16-continuous_torus-d*-M*-v{1,2,3}.json` | seed-derived torus witnesses (d=4..8, 3 variants each) |

Reproduce:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w16
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error torus_engine.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error search_dissociated.py
```

Limitations: denominator-2 HNF family only is claimed maximal under the theta bound
input; the broader rational-lattice `m>=2` search is only partially explored; large
witness exact pairwise checks rely on the mathematically equivalent integer/algebraic
formulation rather than `O(M^2)` Fraction loops (documented per witness in
`results.json`).
