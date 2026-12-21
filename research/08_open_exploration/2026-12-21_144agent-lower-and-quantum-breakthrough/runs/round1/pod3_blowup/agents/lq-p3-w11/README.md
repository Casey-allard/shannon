# lq-p3-w11 — private-pair census and one-coordinate expansion lifts

Agent: `lq-p3-w11` (Pod 3, tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3`, shared task `task-24`).
Status: **computer-assisted (exact arithmetic)** for all reported census/extension
numbers; the larger coordinate-blow-up search was not completed before the
Round-1 hard sync (see "Incomplete / killed work" below).

All work is under
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w11/`.
No other directory was written. Python was always invoked as
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## 1. Exact private-pair census (`census.py` → `census_output.json`, `census_private_neighbours.json`)

For each seed code `I ⊂ Z_7^d` (d = 4..8) we computed the exact integer box
counts
`n(q) = # { x ∈ I : q - x ∈ {-1,0,1}^d mod 7 }`
by **two independent exact integer methods**:
1. `neighbor_counts_separable`: d rounds of cyclic 3-tap `np.roll` integer
   convolutions on the full `7^d` table;
2. `neighbor_counts_bincount`: direct enumeration of all `3^d` neighbours of
   every centre with `np.bincount`, no convolution.

The two `int32` tables are asserted identical for all d. Independence of each
seed is re-verified by (i) `n(x) == 1` for every `x ∈ I` and (ii) the direct
cyclic-coordinate Chebyshev check in `lib_w11.py`.

### Census table (exact)

| d | seed M | addable n=0 | private n=1 | centres with private | max endpoint-disjoint private pairs | centre private-degree histogram | edges of private confusability graph |
|---:|---:|---:|---:|---:|---:|---|---:|
| 4 | 108 | 0 | 6 | 6 | 6 | `{0:102, 1:6}` | 2 |
| 5 | 367 | 0 | **7** | 7 | 7 | `{0:360, 1:7}` | 2 |
| 6 | 1118 | 0 | 219 | 214 | 214 | `{0:904, 1:209, 2:5}` | 77 |
| 7 | 3686 | 0 | 1261 | 1257 | 1257 | `{0:2429, 1:1253, 2:4}` | 2929 |
| 8 | 12143 | 0 | 2194 | 1866 | 1866 | `{0:10277, 1:1540, 2:324, 3:2}` | 7657 |

- **All five seeds are maximal** (no addable vertex with 0 neighbours).
- **Small-count histograms** (number of q ∉ I with n(q)=k), from
  `census_output.json` (full histograms stored there):
  - d=4: `{1:6, 2:290, 3:684, 4:752, 5:398, 6:141, 7:19, 8:2, 9:1}`
  - d=5: `{1:7, 2:231, 3:1504, 4:3122, 5:3681, 6:3887, 7:2787, 8:948, 9:205, 10:68}`
  - d=6: `{1:219, 2:1524, 3:4713, 4:9873, 5:15307, 6:19023, ...}`
  - d=7: `{1:1261, 2:10278, 3:19721, 4:44575, 5:52822, 6:87113, ...}`
  - d=8: `{1:2194, 2:41279, 3:87152, 4:143882, 5:152770, 6:302259, ...}`
- **d=5 "known 8 private pairs" claim: REFUTED for the supplied seed.**
  `d5_M367.txt` has exactly **7** private neighbours (7 different centres,
  degree 1 each; maximum endpoint-disjoint private pair family = 7).
  The seven explicit pairs `(center r(q), private q)` are in
  `census_private_neighbours.json` → `"5" → "private_neighbours"`.
- **Same-centre non-confusable private pairs: 0 for every seed.** Equivalently,
  for every centre all its private neighbours are mutually confusable
  (a clique in the private confusability graph). Consequently no 1-centre
  replacement `I \ {r} ∪ {q1,q2}` enlarges any seed in the same dimension.
- Per-centre degree distribution and an explicit maximum endpoint-disjoint
  matching are in `census_output.json` / `census_private_neighbours.json`.
  Since every private q has a unique centre r(q), the maximum
  endpoint-disjoint family size equals the number of centres with degree > 0.

## 2. Exact one-extension tests, d → d+1 (`extensions.py` → `extensions_output.json`)

Let `P` be the set of private neighbours, `r(q)` the unique centre of
`q ∈ P`. Consider adding `(q,c)` for `q ∈ S ⊆ P` to `I × {0}` in `Z_7^{d+1}`.

**Exact condition.** For a fixed level `c`:
- two new words `(q,c),(q',c)` conflict iff `q,q'` are confusable in `Z_7^d`;
  hence `S` must be independent in the private confusability graph `G_P`;
- a new word `(q,c)` conflicts with old `(x,0)` iff `cyc_dist(c,0) <= 1` and
  `x = r(q)` (the only neighbour of q in I).

Therefore:
- **c ∈ {2,3,4,5}:** distance from 0 is ≥ 2, so cross-level conflicts are
  impossible; **valid iff `S` is an independent set of `G_P`**. The maximum
  extension size is `M + α(G_P)`. Inclusion-maximal valid expansions are
  exactly `I ∪ {(q,c) : q ∈ S}` for `S` a maximal independent set of `G_P`.
- **c ∈ {1,6}:** with all of I kept at level 0, the only valid `S` is `∅`
  (every private q conflicts with its centre `(r(q),0)`).
  If one deletes the centres `R(S) = {r(q):q∈S}`, the set
  `(I \ R(S)) × {0} ∪ {(q,c):q∈S}` is independent for any independent
  `S ⊆ P`, and has size `M - |R(S)| + |S|`. Because each centre's private
  neighbours form a clique, any independent S uses at most one q per centre,
  so `|S| <= |R(S)|` and the size never exceeds `M`. Thus the best c=1 or c=6
  expansion is trivial (`S=∅`, size M).

### Exact fixed-c results

| d → d+1 | seed M | α(G_P) | max at c=2,3,4,5 (= M+α) | c=1,6 max | simple product 3M | baseline threshold in d+1 |
|---|---:|---:|---:|---:|---:|---:|
| 4→5 | 108 | 4 | 112 | 108 | 324 | 368 |
| 5→6 | 367 | 5 | 372 | 367 | 1101 | 1198 |
| 6→7 | 1118 | 161 | 1279 | 1118 | 3354 | 3904 |
| 7→8 | 3686 | 669 | 4355 | 3686 | 11058 | 12721 |
| 8→9 | 12143 | 1065 | 13208 | 12143 | 36429 | 41455 |

`α(G_P)` was computed exactly: components of size ≤ 22 by exhaustive
branch-and-bound (`mis_exact_small`), larger components by exact binary MILP
with HiGHS via `scipy.optimize.milp` (status optimal; explicit independent-set
witness stored; for d=6 the 7 small components plus 95 isolated vertices were
solved exhaustively). For d=6 the total number of maximal independent sets of
`G_P` is exactly
`51,298,814,505,517,056` (product over components; explicit list too large to
store). d=7 and d=8 contain a component with >20 vertices, so the number of
maximal independent sets was not enumerated (the generator condition is still
exact); this is recorded as `num_maximal_independent_sets_P: null`.

### Universal mixed-level bound (d+1, all levels allowed)

Allow any private q to be placed at an arbitrary subset `L_q ⊆ Z_7` of new
levels while keeping every `(x,0)`, `x∈I`. Two facts:
1. For each centre x, `0 ∈ L_x` (the old word) and every `c ∈ L_q`
   (q private to x) must have `cyc_dist(c,0) >= 2`; also for q,q' both private
   to x they are confusable, so every pair of levels in `L_q × L_q'` must be
   at cyclic distance ≥ 2, and each `L_q` is independent in `C_7`.
2. Since every centre's private set `P_x` is a **clique** in `G_P` (verified:
   0 non-confusable same-centre pairs), `{0} ∪ ⋃_{q∈P_x} L_q` is an
   independent set in `C_7`, hence has size ≤ `α(C_7) = 3`. (If x is deleted
   from level 0, `⋃ L_q` is still independent in `C_7`, size ≤3.)

Summing over centres gives the exact upper bound **`|I'| ≤ 3|I|`**. It is
attained by the product embedding `I × {0,2,4}` (or `I × {0,2,5}`, etc.), with
no private neighbours needed. **Hence no level assignment/one-coordinate
extension using private neighbours can beat the simple product embedding in
dimension d+1.** This is a proof, not a search result.

### Materialised valid expansions (not baseline-beating)

Two explicit witnesses were materialised and verified by both exact methods
(box convolution + direct cyclic Chebyshev loop):

| witness file | d | M | sha256 | relation to baseline |
|---|---:|---:|---|---|
| `lq-p3-w11-expand1-d5-M112-v1.json` | 5 | 112 | `f7d3c5c694d60d2f6c9b708da9b77c97688146300715450de6d1dc374a2ca108` | `112^5 = 1.76e10 < baseline`; far below d=5 record 367 |
| `lq-p3-w11-expand1-d6-M372-v1.json` | 6 | 372 | `453f2f805372121a54cc927810f2e57db847033758e0d628f968f86d3edb1799` | `372^6 = 2.65e15 < baseline`; far below d=6 record 1118 |

Witness ids are the file stems; both have `beats_baseline = false`, kind
`discrete_z7`, and are valid one-extensions `I × {0} ∪ S × {2}` with
`S` an exact maximum independent subset of `G_P` for d=4 (|S|=4) and d=5
(|S|=5). Larger-d expansions were not materialised (only exact sizes/conditions
saved in `extensions_output.json`); none can beat the baseline or the product
embedding of the same dimension by the bounds above.

## 3. Coordinate blow-up expansion (`expansion_blowup.py`) — formulated, not completed

We formulated the Bohman–Holzman/Zhu-style one-coordinate-to-two expansion:
replace coordinate i by `(a,b) ∈ Z_7^2`, with `S_v ⊆ Z_7^2` for each coordinate
value v. The lift
`L(I) = {(x_0,…,x_{i-1},a,b,x_{i+1},…): x∈I, (a,b)∈S_{x_i}}`
is independent iff each `S_v` is independent in `C_7^2` and `S_v ∪ S_w` is
independent whenever `{v,w}` is an edge of the exact constraint graph `G_i`
(`{v,w}` edge iff some x,y∈I agree within cyclic distance 1 in all coordinates
except i and have x_i=v, y_i=w). `expansion_blowup.py` computes `G_i` exactly
by integer box convolution on the projection Z_7^{d-1} and sets up the exact
binary MILP `max Σ_v n_v |S_v|` (7·49 = 343 binaries, ~7.5k constraints).

**What completed:** for every seed and every coordinate i, `G_i` was computed
exactly (see the script; standard seeds have the 14-edge far graph
`{v,w}: cyc_dist(v,w) ∈ {2,3}` on Z_7, with d=7 i=5 having the 12-edge variant
missing (0,4),(1,5)). The MILP itself for d=4 i=0 did not finish within the
~10-minute window before the hard sync; it was killed (no optimal value,
no `expansion_blowup_output.json`). We do not claim any coordinate-blow-up
optimum or lift size. The `G_i` computations were printed to stdout and are
reproducible by `expansion_blowup.py` (main loop); the MILP code is retained
for a Round-2 continuation.

## Files

- `lib_w11.py` — exact Z_7^d parsers, integer box convolution, direct
  Chebyshev verification, baseline exact comparison.
- `census.py` — private-pair census (`census_output.json`,
  `census_private_neighbours.json`).
- `extensions.py` — exact d→d+1 extension tests, α(G_P), maximal independent
  sets, mixed-level bound, two witness JSONs.
- `extensions_output.json` — full exact extension output (includes explicit
  d=4/d=5 maximal independent sets and α(G_P) witness sets).
- `expansion_blowup.py` — coordinate blow-up formulation (MILP run incomplete).
- Witnesses: `lq-p3-w11-expand1-d5-M112-v1.json`,
  `lq-p3-w11-expand1-d6-M372-v1.json`.

## Reproduction commands

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w11
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error census.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error extensions.py
# incomplete, do not expect fast completion:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error expansion_blowup.py
```

## Kills / falsifiers / incomplete items

1. **d=5 "8 private pairs" claim refuted**: exact private count is 7 (both
   independent exact methods agree; explicit 7 pairs stored). Falsifier:
   `census.py` output `census_output.json["5"]["private_neighbour_count"] == 7`.
2. **Private-neighbour d+1 extensions cannot beat product 3|I|**: exact proof
   via `α(C_7)=3` and clique private sets (`extensions_output.json` →
   `universal_mixed_level_theorem`).
3. **Coordinate blow-up MILP**: killed at hard sync while solving d=4 i=0;
   no result claimed. Round-2 should warm-start or reduce by symmetry
   (G_i is vertex-transitive for 8 of 9 coordinates; enumerate independent
   sets of C_7^2 / use LP dual clique bounds).
4. Baseline relation: no witness produced beats `3.2588407547461085`; best
   valid expanded sets are below the simple product embedding of the same
   dimension. Closed upper-bound buckets 1–37 are untouched (this is
   lower-bound/witness work only).

## Closed-bucket check

This is a constructive lower-bound / finite-code census, not an upper-bound
proposal. It uses no spectral relaxation or closed engine from Buckets 1–37
and no 2026-12-20 tournament data as evidence; only the campaign seed files.
