# p4-w22 — 1D-slice / fiber / projection diagnostics and exact unbalanced-slice counterexamples

**Agent:** `p4-w22` (Pod 4, `pod4_witness`)  
**Status:** `computer-assisted (exact arithmetic)` — finite exact verification and diagnostics only; no asymptotic bound claimed.

## 1. What was run

Standalone script: [`script.py`](script.py) (stdlib only, deterministic, no external imports).
Exact captured output: [`captured_output.txt`](captured_output.txt) (byte-identical to [`output.json`](output.json)).

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4-w22
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
python3 -B -W error script.py > captured_output.txt
```

The script reads the nine staged coordinate files from `../data/` **read-only**, records
raw-file sha256 and parse counters, runs its own exact zero-conflict verifier, computes
all 1D/2D/3D slice histograms, builds the counterexample witnesses in `witnesses/`, and
prints/writes the same JSON.

### Exact verifier

For `M` vertices, coordinate bitmasks `B[j][a]` are Python big integers whose bit `i`
is set iff vertex `i` has coordinate `j` equal to `a`. For each vertex `u`, the
closed-neighborhood mask is

```
m(u) = AND_{j=0..d-1} ( B[j][u_j-1] | B[j][u_j] | B[j][u_j+1] )   (indices mod 7)
```

and `m(u)` with bit `u` removed must be `0` for every `u`. The exact conflicting-pair
count is `sum_u popcount(m(u) \ {u}) / 2`. Positive controls (a duplicated vertex and an
adjacent pair) both FAIL with exactly one conflicting pair; a separated pair PASSES.
The verifier is independent of the lead's verifier and of any pod-6 code.

**Axes convention:** coordinates are the columns `0..d-1` exactly as stored
left-to-right in each whitespace-separated data row; values are integers `0..6`.
No column permutation, base-7 reversal, or bit reversal is applied.

## 2. Exact verification of the nine staged records

All nine files parse with zero duplicates, zero ragged/malformed rows, zero
out-of-range values, and **zero conflicting pairs**. All nine have `M` equal to the
expected size and rate `M^(1/d)` as listed. Full sha256 values and per-file comments
are in `output.json → records.<key>.parse`.

| key | d | M | rate M^(1/d) | exact conflict pairs | pass | sha256 (short) |
|---|---:|---:|---:|---:|:---:|---|
| d4_108 | 4 | 108 | 3.223709795471 | 0 | PASS | `fe438f33338f2401…` |
| d5_367 | 5 | 367 | 3.257865966784 | 0 | PASS | `d10f43a2b03eb020…` |
| d6_1109 | 6 | 1109 | 3.217278013254 | 0 | PASS | `57cf1b4d244de111…` |
| d7_3686 | 7 | 3686 | 3.232272032089 | 0 | PASS | `a03c223141d149a9…` |
| d7_3670 | 7 | 3670 | 3.230263938885 | 0 | PASS | `49882cd1b4a7c0a5…` |
| d8_12143 | 8 | 12143 | 3.239968212767 | 0 | PASS | `79e5decb5fe82755…` |
| d8_12119 | 8 | 12119 | 3.239167066444 | 0 | PASS | `309ed5c74d8652c5…` |
| d8_12111 | 8 | 12111 | 3.238899709160 | 0 | PASS | `48285d23a642ab41…` |
| d8_10633 | 8 | 10633 | 3.186632467738 | 0 | PASS | `8b7e0a13868f0652…` |

(The full 64-hex hashes are in `output.json → records_summary[*].sha256`.)

## 3. 1D fiber profile (exact counts; float summaries are functions of exact counts)

For every record all **7d** fibers were counted exactly. `std` is the population
standard deviation over all `7d` slice counts around `mean = M/7`; `max_dev` is
`max |c[j][a] - M/7|`; `ent_mean`, `ent_min`, `ent_max` are Shannon entropies
`H_j = -sum_a (c[j][a]/M) log(c[j][a]/M)` normalized by `log 7`, averaged/min/maxed
over coordinates. (The pooled-over-`7d` normalized entropy is also stored in
`output.json`.) `max_frac = max c / M`.

| key | min | max | mean=M/7 | std | max_dev | ent_mean | ent_min | max_frac | all 1D nonempty | max/min |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|---:|
| d4_108 | 14 | 17 | 15.428571 | 0.728431 | 1.571429 | 0.999428894 | 0.998506326 | 0.157407 | yes | 1.214285714 |
| d5_367 | 48 | 56 | 52.428571 | 2.004077 | 4.428571 | 0.999623821 | 0.999335400 | 0.152589 | yes | 1.166666667 |
| d6_1109 | **8** | **359** | 158.428571 | 66.202483 | 200.571429 | 0.948736078 | 0.693540128 | 0.323715 | yes | **44.875** |
| d7_3686 | 375 | 734 | 526.571429 | 92.207840 | 207.428571 | 0.992224903 | 0.973053510 | 0.199132 | yes | 1.957333333 |
| d7_3670 | 367 | 734 | 524.285714 | 98.690198 | 209.714286 | 0.991010508 | 0.969570350 | 0.200000 | yes | 2.000000000 |
| d8_12143 | 1468 | 2184 | 1734.714286 | 176.967079 | 449.285714 | 0.997385803 | 0.992481797 | 0.179857 | yes | 1.487738420 |
| d8_12119 | **1105** | 2202 | 1731.285714 | 201.576972 | 626.285714 | 0.996510875 | 0.987569751 | 0.181698 | yes | 1.992760181 |
| d8_12111 | 1468 | 2202 | 1730.142857 | 151.440869 | 471.857143 | 0.998043261 | 0.991290227 | 0.181818 | yes | 1.500000000 |
| d8_10633 | 1225 | 1813 | 1519.000000 | 94.435163 | 294.000000 | 0.999006846 | 0.994415400 | 0.170507 | yes | 1.480000000 |

**Answer to "all 1D slices nonempty?":** yes for all nine records (minimum slice
over all `7d` slices is positive in every record). **But the record profiles are not
near-uniform:** `d6_1109` coordinate 5 has exact counts
`[19, 40, 327, 8, 359, 8, 348]` (min 8, max 359, ratio **44.875**, normalized
entropy 0.69354); `d7_3686` and `d7_3670` have max/min ratios **1.957** and **2.0**;
`d8_12119` has ratio **1.993**; `d8_12143`, `d8_12111`, `d8_10633` have ratios
1.488, 1.5, 1.48. Per-coordinate exact counts for all `7d` fibers are in
`output.json → records.<key>.profile.ones.per_coordinate[*].counts`.

## 4. 2D and 3D slice profiles

For each coordinate pair `(j,k)` all 49 counts `c[j,k][a,b]` were computed exactly;
for each triple `(j,k,l)` all 343 counts were computed exactly.

- `output.json → records.<key>.profile.pairs.per_pair` contains, for every pair,
  the full 49-count array in order `a*7+b`, plus `min`, `max`, `mean=M/49`, `std`,
  `max_deviation_abs`, `empty_slices`, `max_fiber_fraction`, `min_nonempty`, and a
  histogram of the 49 counts.
- `pairs.aggregate` contains the pooled `min/max/mean`, `histogram_all_pairs`
  (the distribution over all `49*C(d,2)` 2D slices), total empty count, and the
  list of pairs with an empty slice.
- `records.<key>.profile.triples.per_triple` has for every triple its exact
  `[min, max, mean=M/343, std, empty_slices, nonempty_slices, max_fiber_fraction]`;
  `triples.aggregate` pools min/max/empty totals and lists triples containing an
  empty slice.

Summary (all 2D/3D counts exact integers):

| key | 2D min | 2D max | 2D mean | 2D empty / total | pairs with empty | 2D median | 2D #distinct counts | 3D min | 3D max | 3D mean | 3D empty / total | triples with empty |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| d4_108 | 1 | 4 | 2.204082 | 0 / 294 | 0 | 2 | 4 | 0 | 2 | 0.314869 | 967 / 1372 | 4/4 |
| d5_367 | 4 | 11 | 7.489796 | 0 / 490 | 0 | 7.5 | 8 | 0 | 4 | 1.069971 | 402 / 3430 | 10/10 |
| d6_1109 | 0 | 55 | 22.632653 | 33 / 735 | 5 | 23 | 32 | 0 | 10 | 3.233236 | 1364 / 6860 | 15/20 |
| d7_3686 | 0 | 367 | 75.224490 | 28 / 1029 | 1 | 72 | 63 | 0 | 55 | 10.746356 | 1114 / 12005 | 11/35 |
| d7_3670 | 0 | 367 | 74.897959 | 39 / 1029 | 1 | 70 | 27 | 0 | 57 | 10.699708 | 1756 / 12005 | 15/35 |
| d8_12143 | 0 | 734 | 247.816327 | 25 / 1372 | 3 | 245 | 129 | 0 | 367 | 35.402332 | 1606 / 19208 | 21/56 |
| d8_12119 | 0 | 738 | 247.326531 | 28 / 1372 | 3 | 253 | 148 | 0 | 362 | 35.332362 | 1992 / 19208 | 23/56 |
| d8_12111 | 0 | 734 | 247.163265 | 70 / 1372 | 3 | 255 | 39 | 0 | 367 | 35.309038 | 3151 / 19208 | 26/56 |
| d8_10633 | 0 | 686 | 217.000000 | 12 / 1372 | 5 | 217 | 25 | 0 | 343 | 31.000000 | 1248 / 19208 | 24/56 |

**Exact refutations already present in the staged records themselves:**
- "Every staged record has all 2D slices nonempty" is false: seven of nine records
  (all with `d≥6`) have empty 2D slices (12–70 empties).
- "Every staged record has all 3D slices nonempty" is false: all nine records have
  empty 3D slices (402–3151 empties).
- "Every staged record is 1D near-uniform with max/min ≤ 1.2" is false:
  `d4_108` (1.214), `d6_1109` (44.875), `d7_3686` (1.957), `d7_3670` (2.0),
  `d8_12143` (1.488), `d8_12119` (1.993), `d8_12111` (1.5), `d8_10633` (1.48).

These are exact facts about the nine staged records, not asymptotic claims.

## 5. `d8_venn_12119.txt` metadata check: claimed `min_1d_slice=1105`

Header comments on the staged file:

```
# source: wick research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_v2x4_12119.json
# d=8 size=12119 rate=3.2391670664444128 min_1d_slice=1105
```

Independent result over all `7*8=56` one-dimensional slices: **min = 1105**, attained
uniquely at `(coordinate 1, value 1)` (0-based column index). **Claim matches: YES.**
The corroborating repository build script
`research/04_specialized_attacks/stage25_theta_c7/primal/build_d8_venn_12119_seed.py`
computes `min(int(np.sum(arr[:, c] == r)) for c in range(8) for r in range(7))`
directly on the stored `vertices` array columns, i.e. the same left-to-right column
order and values 0..6 used here; no reversal or permutation is involved. The staged
file's column order is identical to the source JSON `vertices` rows (first three rows
match the JSON's first three rows).

## 6. Counterexamples (all built deterministically by `script.py`; witnesses in `witnesses/`)

All witnesses pass the same standalone exact verifier on both the in-memory
coordinates and the re-parsed written file, with `0` conflicting pairs. Sizes are
`M < 10633` (the smallest staged d=8 record), so these are **not** high-density
record refutations; they refute universal slice-balance statements only.

| witness / file | d | M | exact zero-conflict | 1D min / max / max-min / max-fiber-frac | 1D entropy mean (norm.) | 1D empty | 2D empty | 3D empty | refutes (universal claim) |
|---|---:|---:|:---:|---|---:|---:|---:|---:|---|
| `ce1_embed_d7_3686_in_d8` — `{(0,v)}`, d7 3686 | 8 | 3686 | PASS | 0 / 3686 / ∞ (6 empty in coord 0) / 1.0 | 0.8682 | 6 | 322/1372 | 7316/19208 | U1, U2, U4: every independent set has all 1D (and 2D/3D) slices nonempty, finite/bounded max/min |
| `ce2_shift_d6_1109_in_d7_to_slice5` — `{(5,v)}`, d6 1109 | 7 | 1109 | PASS | 0 / 1109 / ∞ (6 empty in coord 0) / 1.0 | 0.8132 | 6 | 285/1029 | 5807/12005 | U1, U2: same, shifted occupied slice at value 5 |
| `ce3_product_d5_367_x_d2_10_d7` — 367 × explicit 10-set | 7 | 3670 | PASS | 367 / 734 / 2.0 / 0.20 | 0.99104 | 0 | 39/1029 | 1767/12005 | U3, U5, U6: slices within 1 of M/7; product of dense factors balanced; profile determined by (d,M) |
| `ce4_unequal_stack2_3686_3670_d8` — slices 3686 at 0, 3670 at 2 | 8 | 7356 | PASS | 0 / 3686 / ∞ (5 empty) / 0.5011 | 0.9153 | 5 | 269/1372 | 6123/19208 | U1, U2, U7 (M>d7 records still not balanced) |
| `ce5_unequal_stack3_3686_3670_1109_d8` — slices at 0,2,4 | 8 | 8465 | PASS | 0 / 3686 / ∞ (4 empty) / 0.4354 | 0.9304 | 4 | 223/1372 | 5268/19208 | U1, U2, U7 (M=8465 still not balanced) |
| `ce6_lift_d7_3686_d8_unbalanced_all_nonempty` — appended label counts `[2000,1000,300,150,100,80,56]` | 8 | 3686 | PASS | 56 / 2000 / **35.714** / 0.5426 | 0.9494 | 0 | 87/1372 | 4234/19208 | U8, U2, U3: all 7 slices nonempty yet very unbalanced |

Constructions:
- **CE1 (embedding):** Independent set in `C7^{⊠d}` embedded as `{(0,v)}` remains
  independent in dimension `d+1`; coordinate 0 has one fiber of size M and six empty
  fibers. Generalizes to any lower-dimensional code.
- **CE2 (shifted embedding):** Same with `d=6 → 7`, shifted by `(5,0,…,0)`; shows
  translation relocates the occupied slice but does not remove emptiness.
- **CE3 (product):** If `I1 ⊆ Z7^5` and `I2 ⊆ Z7^2` are independent, then
  `I1 × I2` is independent in `Z7^7`: any pair either differs in the first factor
  (giving a forbidden difference in coords 0..4) or shares the first factor and
  differs in the second. `D2_10 = [(0,0),(0,3),(1,5),(2,1),(2,3),(3,6),(4,2),(4,4),(5,0),(6,5)]`
  is verified independent of size 10; the product has `M=3670` and 1D counts
  `10*c_{d5}(j,a)` in coords 0..4 and `367*c_{D2_10}(k,b)` in coords 5..6, giving
  slices 367/734 in the last two coordinates. This is a verified independent set of
  the same `(d,M)=(7,3670)` as the staged d7 witness, but with different detailed
  per-coordinate counts (entropy mean 0.991037 vs 0.991011).
- **CE4/CE5 (unequal stacks):** If the coordinate-0 support `S ⊆ Z7` is an
  independent set in `C7` (e.g. `{0,2}` or `{0,2,4}`), then for arbitrary
  independent sets `I_s ⊆ Z7^{d-1}` the union `∪_{s∈S} ({s} × I_s)` is independent:
  cross-slice pairs automatically differ by `2` or `4` in coordinate 0, and
  within-slice pairs are controlled by `I_s`. Taking different-size verified codes
  gives explicit large unbalanced sets `M=7356` and `M=8465`.
- **CE6 (projection lift):** Given an independent set `I ⊆ Z7^{d-1}`, appending an
  arbitrary coordinate `f(v) ∈ Z7` to each `v ∈ I` preserves independence because
  the original `d-1` coordinates already separate every pair by a forbidden
  difference. Choosing `f` with value counts `[2000,1000,300,150,100,80,56]` gives an
  all-7-nonempty but highly unbalanced coordinate (`max/min=35.714`, normalized
  entropy 0.649935 in that coordinate), refuting "all slices nonempty ⇒ near-balanced".

**Translation invariance (checked, not a counterexample):** Translating CE3 by
`t=(1,2,3,4,5,6,0) mod 7` still passes the exact verifier and has the identical
sorted multiset of 1D slice counts; translation permutes value labels and cannot
change slice balance. To unbalance a product one must change the factor/code itself
or stack copies, as in CE3–CE6.

### 6b. Exact product decomposition of the staged `d7_3670` witness

`script.py` also checks `d7_WIT_STRIKE3_3670_coords.txt`: projection to the first 5
coordinates has **367** distinct values, every one of the 367 fibers has size
exactly **10**, and all fibers share the same last-2 set

```
{(0,0),(1,3),(1,5),(2,1),(3,6),(4,2),(4,4),(5,0),(6,2),(6,5)}
```

which itself is verified independent in `C7^2`; the first-5 projection is verified
independent in `C7^5`; and the full set is exactly the Cartesian product
(first-5 set) × (last-2 set). This explains its coordinate-5/6 slices `367/734`
(max/min 2.0): the staged d7 M=3670 record is itself a `367 × 10` product code.

## 7. Candidate universal properties: verdict summary

| id | candidate universal claim | verdict |
|---|---|---|
| U1 | every independent set has all 1D slices nonempty | **refuted** (CE1, CE2, CE4, CE5; also records? no—records all nonempty, but general statement false) |
| U2 | finite universal bound on max/min 1D-slice ratio and on deviation from M/7 | **refuted** (CE1/2/4/5: min 0; CE6: ratio 35.714, deviation fraction 0.3997; staged d6_1109: ratio 44.875) |
| U3 | 1D slice counts within 1 of M/7 | **refuted** (CE3, CE6, and staged d6_1109/d7/d8 records) |
| U4 | every independent set has all 2D and 3D slices nonempty | **refuted** (CE1; staged records d≥6 for 2D, all nine for 3D) |
| U5 | product of dense/maximum factors has nearly uniform 1D slices | **refuted** (CE3: 367×10 gives ratio 2.0 in last 2 coords; staged d7_3670 is itself such a product) |
| U6 | 1D slice profile determined by `(d,M)` | **refuted** (d8 M=3686: CE1 embedded vs CE6 lift have wildly different profiles; d7 M=3670 witness vs CE3 differ in detail) |
| U7 | d=8 sizes M=7356 or 8465 force balanced/nonempty slices | **refuted** (CE4, CE5); these are still < 10633 so no claim about record-size codes is refuted |
| U8 | all 1D slices nonempty ⇒ nearly balanced | **refuted** (CE6: all nonempty, max/min 35.714) |
| R1 | every staged record is 1D near-uniform with max/min ≤ 1.2 | **refuted by staged records** (8 of 9; d6_1109 ratio 44.875) |
| R2 | every staged record has all 2D slices nonempty | **refuted by staged records** (d≥6 records have 12–70 empty 2D slices) |
| R3 | every staged record has all 3D slices nonempty | **refuted by staged records** (all nine) |
| — | global translation preserves independence and permutes slice labels | exact invariant confirmed on CE3 |

## 8. What is exact vs numerical / honest scope

- **Exact (computer-assisted exact integer arithmetic):** parse/sha/provenance
  counters; all zero-conflict pass/fail results and conflicting-pair counts; every
  1D/2D/3D slice count, min/max/empty count, and fiber-size histogram; all
  counterexample pass/fail results; the `367×10` product decomposition of `d7_3670`;
  the metadata match `min_1d_slice=1105`.
- **Derived float diagnostics:** mean, population std, absolute deviations,
  normalized Shannon entropies, ratios, fractions — computed in ordinary
  floating point from the exact integer slice counts; they are not
  independently rounded arithmetic certificates.
- **Not proved / not claimed:** no asymptotic lower or upper bound on Θ(C₇); no
  assertion that all record-size or high-density codes are approximately balanced
  (in fact exact record diagnostics show several are not near-uniform at the
  small-constant level, and all have empty 2D/3D slices); no claim that the
  counterexamples affect high-density existence. Counterexample sizes are all
  below the smallest staged d=8 record (`M=10633`), except that CE1/CE6 reuse the
  d7 `M=3686` cardinality at d=8 and CE2 reuses d6 `M=1109` at d=7.
- **Closed-bucket check:** this is an exact verification/diagnostic work product,
  not an upper-bound mechanism candidate; nearest map buckets are Bucket 18
  (high-d record-code Fourier/slice diagnostics) and Bucket 26 (1D-fiber/subcube
  cuts). No closed assumption is being circumvented because no bound is proposed.

## 9. Files in this directory

- `script.py` — standalone deterministic script (also writes `output.json` and `witnesses/`).
- `output.json` — full machine-readable results.
- `captured_output.txt` — exact stdout from running `script.py`; byte-identical to `output.json`.
- `submission.json` — evidence-contract submission.
- `README.md` — this file.
- `witnesses/` — six generated counterexample coordinate files, each with header comments and sha256 recorded in `output.json → counterexamples.<name>.witness`.
