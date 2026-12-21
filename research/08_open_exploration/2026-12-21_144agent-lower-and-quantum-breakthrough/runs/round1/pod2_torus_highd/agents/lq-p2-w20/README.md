# lq-p2-w20 — subgroup-quotient discrete codes Z_7^13 / H (d=13)

**Outcome in one line.** No record-beating coset-union code was found in the bounded
search. Exact arithmetic shows the natural quotient constructions are blocked:
`k=7` valid subspaces exist but the forbidden set covers the entire quotient
(`A_7 = 0` for the constructed `H_7`), `k=6/5` leave quotient graphs whose
random-like independence numbers are far below the required `|I|`, and the
`k=8, |I|=1` shortcut is equivalent to a 13-column dissociated set in `F_7^5`
(equivalently a `[13,8]` F_7 linear code avoiding `B`), for which greedy/beam
search only reached 12 columns.

## Setup and exact threshold arithmetic

* `C = union_{r in I} (r + H)`, `H` a `k`-dim F_7 subspace of `F_7^13`.
* `B = {-1,0,1}^13`, `|B| = 3^13 = 1,594,323`, `|F_7^13| = 7^13 = 96,889,010,407`.
* Zero-conflict iff `H ∩ B = {0}` and `I` is independent in the Cayley graph
  `G = F_7^13 / H` (`|G| = 7^(13-k)`) with forbidden set `F = image of B in G`.
* `|C| = |I| * 7^k`; target `M >= 4,675,422 = 4,675,422` (baseline `3.2588407547461085^13`).
* Required `|I|`: `k=5 -> 279`, `k=6 -> 40`, `k=7 -> 6`, `k=8 -> 1`
  (`k=8`, `|I|=1` gives `M = 7^8 = 5,764,801`, rate `7^(8/13) = 3.3116... < vartheta(C_7)`).

## Exact/numerical results (files in this directory)

| k | `|G| = 7^(13-k)` | random valid-H rate (sample) | `|F|` observed (sample) | `|A| = |G|-|F|` | required `|I|` | heuristic random-like alpha |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5,764,801 | 8/11 | mean 1,405,052 (min 1,274,271, max 1,460,349) | mean 4,359,749 | 279 | ~86 |
| 6 | 823,543 | 20/57 | mean 715,136 (min 662,437, max 739,047) | mean 108,407 (max 161,106) | 40 | ~12 |
| 7 | 117,649 | ~0.001 (Poisson pair model); constructed explicitly | 117,649 (all cosets hit) | **0** | 6 | <= 1 (since A_7=0) |

Notes:
* Random-H validity: bad cube vectors come in `+/-` pairs, so the Poisson pair
  model gives `P(valid) ~ exp(-(3^13-1)(7^k-1)/(2(7^13-1)))`, i.e.
  `~e^-1.03 = 0.356` for k=6 and `~e^-6.78 = 0.00114` for k=7.  k=6 observed
  20/57 = 0.351; expected nonzero cube vectors observed 2.067 vs model 1.936.
* `k=6` structured small-entry tests (`{-1,0,1,2}`, `{-2..2}`, `{0,1,2,3}`,
  `{-3..3}` entries; 8 valid H each) gave `|F|` in 628,239..748,115, best
  `|F| = 628,239` (`|A| = 195,304`); no large reduction of `|F|`.
* `k=7` **exact certificate** (`h7_candidate.json`, sha256
  `89e8882f075b8273db44af73f1629db3628262ee9966f6eb3248ae167e8741bf`):
  `H_7` (7x13 RREF basis) satisfies `H_7 ∩ B = {0}` (checked by enumerating all
  7^7 = 823,543 codewords) and `F_7 = image(B)` is the whole of
  `F_7^6` (`|F_7| = 117,649`, `A_7 = |G_7 \ F_7| = 0`). Construction: extend a
  valid `H_6` by a coset `h + H_6` whose six nonzero multiples all lie outside
  `F_6` (round 0: `|A_6| = 104,850`, `1434` good line generators). Consequence
  for this `H_7`: every two distinct cosets conflict, so `|I| <= 1` and
  `|C| <= 7^7 = 823,543` (rate `7^(7/13) = 2.8513`), far below target.
* `k=8` (`|C| = 7^8` if `|I|=1`): equivalent to a 5x13 parity-check matrix `P`
  over F_7 whose 13 columns are dissociated in `F_7^5` (all `2^13 = 8192` subset
  sums distinct; no nonzero `x in {-1,0,1}^13` with `Px=0`).  Greedy construction
  (40 seeds) reached 11 mostly, best 12; beam search (width 150, from 8-sets)
  reached `m=12` with `D = S-S = F_7^5` (no admissible 13th column).  Small
  analogues: exact brute force `F_7^2` max = 5 (`[1,7,9,11,22]`); beam reached
  only 7 in `F_7^3` and 10 in `F_7^4`; product construction gives 12 = 5+5+2 in
  `F_7^5`.  Existence of a 13-set remains open in this search.
* Heuristic random-like estimates (NOT certified upper bounds): expected number of
  independent `m`-sets is `C(|A|,m-1)*(|A|/|G|)^{C(m-1,2)}`; this gives alpha ~
  12-13 for k=6 (density 0.13-0.24) vs required 40, and ~86 for k=5 (density
  0.758) vs required 279. No Hoffman/eigenvalue bound was computed; the exact
  spectral formula (not evaluated) is `lambda_chi = sum_{f in F} chi(f)`,
  `Hoffman: alpha <= |G| * (-lambda_min)/(|F|-lambda_min)`.

## Scripts and commands

All Python runs: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

* `qlib.py` — exact F_7 linear algebra, cube enumeration, fast exact coset projection.
* `explore_stats.py k6` -> `k6_run.log`, `explore_stats_output.json` (k=6 sample).
* `explore_stats.py k5` -> `k5_run.log` (k=5 sample).
* `explore_stats.py h7` -> `h7_run.log`, `h7_candidate.json` (exact H_7 certificate).
* `dissoc_greedy.py` -> `dissoc_greedy.log`, `dissoc_greedy_output.json`.
* `dissoc_beam.py 1 150` -> `dissoc_beam_1.log`, `dissoc_beam_output_1.json`.
* `dissoc_small_n.py 3 8 1` / `... 4 11 2` -> `dissoc_n3.log`, `dissoc_n4.log`.
* `small_dissoc.py` -> exact max 5 in F_7^2.

## Status

`numerical` (exact-arithmetic checks of constructed objects + heuristic
obstruction analysis; no certified record witness in this family).
