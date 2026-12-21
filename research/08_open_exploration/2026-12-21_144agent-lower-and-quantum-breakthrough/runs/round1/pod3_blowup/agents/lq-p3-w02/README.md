# lq-p3-w02 — Exact strong-product expansion engine and pure-product kill record

**Pod:** `pod3_blowup` (Pod 3, Round 1)  
**Agent:** `lq-p3-w02`  
**Timeline refs:** tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3`; shared task `task-24`  
**Write scope:** only this directory (`.../runs/round1/pod3_blowup/agents/lq-p3-w02/`).

## Result in one line

The exact strong product of independent sets obeys the block lemma and size
multiplicativity; over **all 56 multisets of seeds d4..d8 with at least two
factors and total dimension D <= 20** (and all **201 ordered seed products with
D <= 20**, including all 16 with D <= 12), **zero products beat the certified
baseline**. The maximum product root is exactly `367^(1/5)` ≈
`3.2578659667835159504`, strictly below the baseline
`3.2588407547461085`, because `367 * 10^80 < 32588407547461085^5`.
Three best-per-dimension product witnesses with D <= 10 and M <= 200,000 are
materialized and independently verified; the other 53 multiset products are
stored as labelled compact generators plus a streaming/exact verifier.

## Deliverables

| File | Contents |
|---|---|
| `build_products.py` | Exact enumeration, baseline arithmetic, witness materialization, compact generators, kill record. |
| `verify_witnesses.py` | Independent exact verifier for seeds, materialized witnesses, compact generators and table consistency. |
| `product_table.json` | Seed table, all 61 nonempty seed multisets with D <= 20 (5 singles + 56 products), all exact baseline verdicts, best products by dimension, max-root proof data. |
| `ordered_products.json` | All 201 ordered seed products with D <= 20, plus the separate small-D set of 16 rows with D <= 12. |
| `kill_record.json` | Rigorous pure-product closure kill record with block-lemma proof, root-closure proof, exact arithmetic checks, best products by dimension. |
| `verification_report.json` | Exact verification results for seeds, witnesses, compact generators, small block-lemma examples, and table recomputation. |
| `build_manifest.json` | SHA-256 manifest of generated outputs, materialized witnesses and compact generators. |
| `lq-p3-w02-discrete_z7-d8-M11664-v1.json` | Materialized witness: d4 x d4, d=8, M=11664. |
| `lq-p3-w02-discrete_z7-d9-M39636-v1.json` | Materialized witness: d4 x d5, d=9, M=39636. |
| `lq-p3-w02-discrete_z7-d10-M134689-v1.json` | Materialized witness: d5 x d5, d=10, M=134689. |
| `compact_generators/*.json` | 53 labelled `representation: compact_generator` files for all remaining multiset products. |
| `build_stdout.txt`, `verify_stdout.txt` | Captured exact run logs. |
| `shared_verifier_d8_stdout.txt` | Captured shared Pod-6 verifier run on the d8 materialized witness (accepted, both methods pass). |

## Exact commands run

Run from this agent directory with the pinned Python:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w02

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  build_products.py > build_stdout.txt 2> build_stderr.txt

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  verify_witnesses.py > verify_stdout.txt 2> verify_stderr.txt
```

The shared Pod-6 verifier was additionally run on the d8 materialized witness:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/checks/verify_lower_and_quantum.py \
  --witness research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w02/lq-p3-w02-discrete_z7-d8-M11664-v1.json \
  > shared_verifier_d8_stdout.txt 2> shared_verifier_d8_stderr.txt
```

No package installs, no GPU, no OR-Tools, no git, no `__pycache__`/`.pyc`.
Only seeds were read from outside the agent directory (plus the allowed shared
`checks/verify_lower_and_quantum.py` and campaign protocol files).

## 1. Exact product construction and block lemma

Let `A_i` be an independent set in `Z_7^{d_i}` under cyclic Chebyshev distance
`>= 2` (equivalently no pair is coordinatewise within cyclic distance 1).
Define the Cartesian concatenation

```
A_1 x ... x A_k = { concat(a_1,...,a_k) : a_i in A_i } subset Z_7^{D},
D = sum_i d_i,  M = prod_i M_i.
```

**Block lemma (proved).** If every `A_i` is independent, then the concatenation
set is independent of exact size `M`. Indeed, two distinct product words differ
in some factor `i`; since `A_i` is independent, that factor pair differs by
cyclic distance `>= 2` in at least one coordinate, and the corresponding global
coordinate of the concatenated words has the same cyclic distance `>= 2`.
Distinctness and the cardinality `prod M_i` follow from the Cartesian product
bijection.

The same lemma is numerically exercised in `verification_report.json` on the
4 x 4 subset example (16 points in d=8, full direct Python pairwise check, zero
conflicts) and on a contrapositive example (a conflicting factor creates an
explicit conflict).

## 2. Seeds and exact baseline arithmetic

Baseline: `B = 32588407547461085 / 10^16 = 3.2588407547461085`. A size `M` in
dimension `D` beats it iff the exact integer inequality

```
M * 10^(16*D) > 32588407547461085^D
```

holds. All 56 multiset product verdicts and all 201 ordered product verdicts
were evaluated with Python arbitrary-precision integers; Decimal roots with an
80-digit context are display-only.

| d | seed M | seed SHA-256 (prefix) | root (50 sig digits) | beats baseline? |
|---:|---:|---|---|---|
| 4 | 108 | `fe438f33338f2401...` | 3.2237097954706257586600144701177917314112488615518 | false |
| 5 | 367 | `d10f43a2b03eb020...` | 3.2578659667835159504124796686557824540204396965501 | false |
| 6 | 1118 | `44dc88356a469f9d...` | 3.2216149645731530163796724581809338782366436956920 | false |
| 7 | 3686 | `a03c223141d149a9...` | 3.2322720320894334686875433007131782179339599610932 | false |
| 8 | 12143 | `79e5decb5fe82755...` | 3.2399682127669967946448030942650408287392917237367 | false |

Full seed hashes and 50-digit roots are in `product_table.json` and
`build_manifest.json`.

## 3. Pure-product root closure and kill record

For factor roots `r_i = M_i^(1/d_i)`, the strong-product root is

```
M^(1/D) = prod_i M_i^(1/D) = prod_i r_i^(d_i/D) = r_1^{w_1} ... r_k^{w_k},
w_i = d_i/D > 0, sum_i w_i = 1.
```

This is the size-weighted geometric mean of the factor roots, so it is at most
`max_i r_i` (strict unless every factor attains that maximum). Among the five
seeds, `367^(1/5)` is the strict maximum, checked exactly by
`367^4 > 108^5`, `367^6 > 1118^5`, `367^7 > 3686^5`, and `367^8 > 12143^5`
(all true; exact LHS/RHS integers are stored in `kill_record.json`).

The maximum factor root itself is below baseline, checked exactly by

```
367 * 10^80 < 32588407547461085^5   (true)
```

and hence no pure product of these seeds beats the baseline. The exact
row-by-row enumeration confirms this for every multiset product with D <= 20
and every ordered product with D <= 20:

- multisets D <= 20: **61 total** = 5 single-seed context rows + **56 products**
  with at least two factors; **0** beat the baseline.
- ordered products D <= 20: **201 total**; **0** beat the baseline.
- ordered products restricted to small dimension D <= 12: **16 total**; **0**
  beat the baseline.
- maximum product root: `367^(1/5)`, attained exactly by the all-d5 products
  `d5xd5` (D=10), `d5xd5xd5` (D=15), `d5xd5xd5xd5` (D=20), plus the single-seed
  context row d5.

### Best product by dimension (products with >= 2 factors, D <= 20)

| D | best M | factors | root (truncated) | beats baseline? |
|---:|---:|---|---|---|
| 8 | 11,664 | d4 x d4 | 3.223709795470625758... | false |
| 9 | 39,636 | d4 x d5 | 3.242640994279939929... | false |
| 10 | 134,689 | d5 x d5 | 3.257865966783515950... | false |
| 11 | 410,306 | d5 x d6 | 3.238042416299780870... | false |
| 12 | 1,352,762 | d5 x d7 | 3.242911645231405120... | false |
| 13 | 4,456,481 | d5 x d8 | 3.246840298618812433... | false |
| 14 | 14,546,412 | d4 x d5 x d5 | 3.248070299322350077... | false |
| 15 | 49,430,863 | d5 x d5 x d5 | 3.257865966783515950... | false |
| 16 | 150,582,302 | d5 x d5 x d6 | 3.244224283674486508... | false |
| 17 | 496,463,654 | d5 x d5 x d7 | 3.247302835317059847... | false |
| 18 | 1,635,528,527 | d5 x d5 x d8 | 3.249899235856169137... | false |
| 19 | 5,338,533,204 | d4 x d5 x d5 x d5 | 3.250645247338630634... | false |
| 20 | 18,141,126,721 | d5 x d5 x d5 x d5 | 3.257865966783515950... | false |

Full precision values, exhaustive row counts, seed comparisons and exact
integer inequalities are in `kill_record.json` and `product_table.json`.

## 4. Materialized witnesses

`representation: "materialized_points"`, `kind: "discrete_z7"`, explicit
integer point lists exactly following `WITNESS_FORMAT.md`.

| path | d | M | factors | root (50 sig digits) | beats baseline? | SHA-256 |
|---|---:|---:|---|---|---|---|
| `lq-p3-w02-discrete_z7-d8-M11664-v1.json` | 8 | 11,664 | d4 x d4 | 3.2237097954706257586600144701177917314112488615518 | false | `50004281af14ff474a160281c74aa7a34c271f81d91799548f6326d0496ac011` |
| `lq-p3-w02-discrete_z7-d9-M39636-v1.json` | 9 | 39,636 | d4 x d5 | 3.2426409942799399290689941488358235127816696162725 | false | `7d1d6992215da68ab771710df393596baab42d9eb75d8081449e4ffefdb336fe` |
| `lq-p3-w02-discrete_z7-d10-M134689-v1.json` | 10 | 134,689 | d5 x d5 | 3.2578659667835159504124796686557824540204396965501 | false | `440680320f97c84f52893ce8fd66de73036336b9171053f1122c9cf6e7e62c38` |

These are the best products with D <= 10 and M <= 200,000 (the d8, d9 and d10
best-per-dimension rows). None beats the certified baseline; they are valid
exact product witnesses and sanity/certification artifacts, not lower-bound
improvements.

## 5. Exact verification summary

All results are in `verification_report.json`; `verify_witnesses.py` ended with
`VERIFY_OK` (exit 0). Full exact certificates and sampled helpers are labelled
separately in that JSON.

### Full exact checks (complete)

1. **Seed independence (all five seeds):** full direct cyclic-coordinate
   Chebyshev pairwise check over every pair, exact integer numpy arithmetic:
   - d4: 108 points, 5,778 pairs, 0 conflicts;
   - d5: 367 points, 67,161 pairs, 0 conflicts;
   - d6: 1,118 points, 624,403 pairs, 0 conflicts;
   - d7: 3,686 points, 6,791,455 pairs, 0 conflicts;
   - d8: 12,143 points, 73,720,153 pairs, 0 conflicts.
   Exact big-integer coordinate-value bitset checks also pass for d4, d5, d6
   (0 conflicts), agreeing with the direct method.
2. **All three materialized witnesses — exact block lemma certificate:** factor
   hashes/sizes match seeds, factor independence is exact, Cartesian product
   size `M = prod M_i` matches `len(points)`, and every point is distinct.
   This is a full exact independence proof by the block lemma.
3. **All three materialized witnesses — full exact big-integer coordinate-value
   bitset check over all M points:** 0 conflicts.
   - d8 M=11,664: 1.39 s;
   - d9 M=39,636: 8.73 s;
   - d10 M=134,689: 130.81 s.
4. **d8 materialized witness — full exact direct cyclic pairwise check:**
   68,018,616 pairs, 0 conflicts, 13.82 s. This is a third full exact method for
   d8. For d9/d10 the full `O(M^2 d)` direct all-pairs loop was not run; those
   are covered by the full exact block lemma and full exact big-int bitset
   checks above.
5. **Shared Pod-6 verifier on d8 witness:** `accepted: true`, `status:
   verified`, `conflict_bigint_bitmask` and `conflict_direct_cyclic` both pass,
   `beats_certified_baseline: false`, minimal M to beat baseline at d=8 is
   12,721. Captured in `shared_verifier_d8_stdout.txt`. (The shared verifier was
   not run on d9/d10 to avoid its `O(M^2 d)` direct loop; this is not a
   correctness gap because both exact checks are supplied by
   `verify_witnesses.py`.)
6. **All 53 compact generators:** factor seed hashes, coordinate blocks,
   dimensions, product-size formula, generator shape, and exact block-lemma
   implication all pass (53/53). Three generators with M <= 500,000 were fully
   streamed (count, coordinate range, distinctness); the other 50 were
   deterministic prefix+suffix streamed (256 each) with prefix-64 direct cyclic
   checks. Exact count is the Cartesian product formula and exact independence
   is the block lemma.
7. **Table consistency:** exact recomputation over all 61 multiset rows, all
   201 ordered rows and all best-by-dimension rows found zero mismatches and
   zero baseline beats.

### Deterministic sampled helpers (NOT full certificates; all zero conflicts)

For each materialized witness, in addition to the full exact checks:

- 512 deterministic sampled points (`random.Random(20261221)`) checked against
  all M points: d8 5,971,456 pairs; d9 20,293,120 pairs; d10 68,960,256 pairs;
  0 conflicts.
- 100,000 deterministic pseudorandom unordered pairs (seed `20261222`):
  0 conflicts for all three.
- All pairs inside three explicit two-coordinate slices, each verified by the
  exact direct cyclic routine:
  - d8: slices `(0,1)=(0,0)` size 324 / 52,326 pairs; `(2,3)=(0,0)` size 216
    / 23,220 pairs; `(3,4)=(0,0)` size 240 / 28,680 pairs;
  - d9: slices `(0,1)=(0,0)` size 1,101 / 605,550 pairs; `(2,3)=(0,0)` size
    734 / 269,011 pairs; `(3,4)=(0,0)` size 810 / 327,645 pairs;
  - d10: slices `(0,1)=(0,0)` size 2,569 / 3,298,596 pairs; `(2,3)=(0,0)` size
    2,569 / 3,298,596 pairs; `(4,5)=(0,0)` size 2,808 / 3,941,028 pairs;
  all 0 conflicts.

## 6. Enumerations and ordering

- `product_table.json` contains the complete multiset enumeration of seeds
  d4..d8 with total D <= 20. Multiset factors are sorted nondecreasing; this is
  **all** multisets (including five single-seed context rows), not a sample.
- `ordered_products.json` separately contains **all ordered tuples** of seeds
  with length >= 2 and total D <= 20 (201 rows), with the small-D subset
  D <= 12 (16 rows) also broken out explicitly. Order changes only a coordinate
  permutation of `Z_7^D`, so M, D and independence are invariant; the ordered
  table is retained as requested.
- `kill_record.json` records the exact closure proof and all exact checks; it
  lists the best product for every product dimension D=8..20 and the maximum
  product root `367^(1/5)`.

## 7. Limitations and Round-2 lesson

- This engine covers **pure strong products** (Cartesian concatenation) of the
  five given seeds only. It does not cover twisted/glued products, non-Cartesian
  lifts, nonlinear codes, or new Pod-1/Pod-2 seeds.
- A pure product never exceeds its largest factor root. Therefore any future
  pure-product lift using these seeds is already killed. To beat the baseline
  by a strong-product lift, a factor with root above baseline is necessary
  (or a genuinely non-product glued/twisted construction must be used).
- The d9 and d10 materialized witnesses do not have a full direct all-pairs loop
  (only d8 does), but each has a full exact block-lemma proof and a full exact
  big-integer bitset check over all points, which are complete exact
  independence certificates. The sampled and slice checks are clearly labelled
  helpers only.
- No new lower-bound improvement is claimed; the result is an exact closure
  kill record plus verified product witnesses/compact generators for downstream
  use.
