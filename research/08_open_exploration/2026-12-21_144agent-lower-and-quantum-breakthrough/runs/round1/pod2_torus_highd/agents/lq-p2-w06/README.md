# lq-p2-w06 — continuous-torus packings in d=11,12,13,14 via direct products / block-structured lattices

Agent: `lq-p2-w06` (Pod 2, lead `lq-pod2`), tree `tree-cf3b9aaf4be9b9c1`, shared task `task-23`.
Write scope: this directory only. No git operations. All Python run with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Verdict (honest)

**No threshold was beaten.** All available exact blocks (seeds d4..d8, harvested lattice
d1=3, d2=10, d3=31, d4=105, plus same-pod later low-rate blocks) have individual rate
below the certified baseline `3.2588407547461085`, so every direct product of them also
has rate below the baseline. The best exact direct-product packings obtainable from
currently verified blocks are:

| d | best decomposition | exact M | M^(1/d) | baseline^d (float) | threshold | gap to threshold | beats baseline? |
|---:|---|---:|---:|---:|---:|---:|---|
| 11 | d5 × d6 = 367 × 1118 | **410,306** | 3.238042416 | 440,245.097 | 440,246 | −29,940 (−6.80%) | **No** |
| 12 | d5 × d7 = 367 × 3686 | **1,352,762** | 3.242911645 | 1,434,688.665 | 1,434,689 | −81,927 (−5.71%) | **No** |
| 13 | d5 × d8 = 367 × 12143 | **4,456,481** | 3.246840299 | 4,675,421.891 | 4,675,422 | −218,941 (−4.68%) | **No** |
| 14 | d4 × d5 × d5 = 108 × 367² | **14,546,412** | 3.248070299 | 15,236,455.403 | 15,236,456 | −690,044 (−4.53%) | **No** |

Exact comparisons `Fraction(M) > Fraction("3.2588407547461085")**d` are **False** in all
four dimensions (computed in `outputs/best_products.json` and `outputs/verify_product_specs.json`).
These are best-known-within-pod benchmark packings, not corridor improvements.

## Blocks harvested and verified

`outputs/verify_seeds.json` (tools/pod2_exact.py `verify_discrete`, exact integer methods):

| block | d | M | rate | methods passed |
|---|---:|---:|---:|---|
| seeds/d4_M108.txt | 4 | 108 | 3.223709795 | kdtree + pair + bitset |
| seeds/d5_M367.txt | 5 | 367 | 3.257865967 | kdtree + pair + bitset |
| seeds/d6_M1118.txt | 6 | 1118 | 3.221614965 | kdtree + pair + bitset |
| seeds/d7_M3686.txt | 7 | 3686 | 3.232272032 | kdtree + pair + bitset |
| seeds/d8_M12143.txt | 8 | 12143 | 3.239968213 | kdtree + bitset |

Seed SHA-256 prefixes all match `seeds/README.md`. The embedding x→x/2 into the torus
was also checked directly with the shared `verify_torus` on d4 (108 pts, min_sep = 1)
and d5 (367 pts, min_sep = 1); see `outputs/verify_blocks.json`.

Same-pod blocks harvested (read-only sources, copied to `work/blocks/`):
- `lq-p2-w14/witness_d3_M31_cyclic.json` → d=3, M=31, min_sep 63/62, verified by
  `tools/pod2_exact.py` and campaign `checks/verify_lower_and_quantum.py --witness`
  (`outputs/verify_w14_blocks_pod2exact.json`, `outputs/campaign_verifier_w14_blocks.{log,json}`).
- `lq-p2-w14/witness_d4_M105_cyclic.json` → d=4, M=105, min_sep 1, same verifiers.
- Own explicit lattice blocks: d2 M=10 (`R=<(1,3)> ≤ (Z/10)^2`, min_sep 21/20) and
  d1 M=3 (min_sep 7/6), verified with `verify_torus` (`outputs/verify_blocks.json`).
- Later same-pod outputs checked and not improving: w05 d5≤315, d6≤1050, d7=3255,
  d8=11025, d9=33075 (all lower rate than the corresponding seeds / do not change the
  d=11..14 optima); w14 d5=325, d6=1050; w14 d4=105 and d3=31 only participate in the
  lattice-only table below.

### Lattice-only block-diagonal products

Using only verified lattice blocks d1=3, d2=10, d3=31, d4=105:
d11 = 341,775 (3+4+4, root 3.184691), d12 = 1,157,625 (4+4+4, 3.201086),
d13 = 3,472,875 (1+4+4+4, 3.185150), d14 = 11,576,250 (2+4+4+4, 3.195513)
(`outputs/best_products.json`). These are far below the seed-product packings above.
Block-diagonal lattice construction used: integer B with |det B|=M and
R=adj(B)Z^d mod M of order M; condition `7*max_i min(r_i, M−r_i) >= 2M` for all
nonzero r∈R. A block-diagonal B is valid iff every block is valid, so its product
M=∏M_i and rate is the geometric mean of block rates (re-derived and cross-checked by
`lattice_check.py`, d2 exhaustive; d3 max 31 confirmed by w05 exhaustive and our
independent verification of the w14 witness).

## Method / mathematics

1. **x/2 embedding:** a discrete independent set P⊂Z_7^d maps to P/2⊂(R/(7/2)Z)^d.
   For a,b∈{0..6}, `cyc_{7/2}(a/2,b/2) = cyc_7(a,b)/2`; zero-conflict (some coordinate
   cyc_7 ≥ 2) ⇒ torus packing (some coordinate cyc_{7/2} ≥ 1).
2. **Direct product theorem:** concatenating factor points gives M=∏M_j points in
   d=Σd_j with cyclic L∞ ≥ 1: two distinct tuples differ in some factor j, whose
   witnessing coordinate survives concatenation.
3. **DP optimisation:** maximize integer ∏M over integer dimension partitions of d
   using verified blocks (unbounded knapsack in exact big integers,
   `w06_core.catmull_dp`). Top alternatives are in `outputs/best_products.json`
   (`top_alternatives_d11_to_d14`).
4. **Compact generator + deterministic expansion + exact algebraic verifier:**
   for d=11..14, `outputs/product_spec_d{d}.json` lists factor seed files + SHA-256,
   dimension, M, embedding and the exact separation/cardinality argument.
   `verify_product_spec.py` checks each factor's SHA-256 and exact zero-conflict,
   verifies d=Σd_j, M=∏M_j matter exactly, and gives the exact rational bound verdict.
   `--write-json PATH --max-M N` deterministically expands to a WITNESS_FORMAT
   `continuous_torus` JSON capped at N points (default 200,000) to avoid large files.
   Explicit full d=11 JSON would be ~410k×11 tokens (~tens of MB) and pairwise exact
   verification is O(M²); per the assignment, large‑M products are delivered as this
   compact generator + exact algebraic verifier and explicitly labeled as such.

## Captured commands and outputs

All commands from the campaign root unless noted; environment prefix as above.

- `cd runs/.../agents/lq-p2-w06 && python3 -B -W error make_and_verify.py`
  → `outputs/run_make_and_verify.log`, `outputs/verify_seeds.json`,
  `outputs/verify_blocks.json`, `outputs/best_products.json`,
  `outputs/product_spec_d11..14.json`, `outputs/witness_product_d7_M3670.json`,
  `outputs/verify_small_product_d7.json`.
- `python3 -B -W error verify_product_spec.py outputs/product_spec_d11.json outputs/product_spec_d12.json outputs/product_spec_d13.json outputs/product_spec_d14.json --json-out outputs/verify_product_specs.json`
  → `outputs/verify_product_specs.log`: all four `ok=True`,
  `beats_baseline=False` (d=11 M=410306, d=12 M=1352762, d=13 M=4456481, d=14 M=14546412).
- `python3 -B -W error ../../tools/pod2_exact.py outputs/witness_product_d7_M3670.json`
  → `outputs/verify_small_product_pod2exact.json`: `ok: true`, `min_sep: "1"`,
  M=3670, d=7, sha256 `aa4f178c6563795acd24dc27f4916be3a05aae46ef5ab2fd1d3ea280b126ea4d`.
- `python3 -B -W error checks/verify_lower_and_quantum.py --witness <my>/outputs/witness_product_d7_M3670.json --json-out ...`
  → `outputs/campaign_verifier_d7_product.log/.json`: **status `verified`**,
  `passed: 1, failed: 0`, method `exact_integer_lcm_pairwise`, 6,732,615 pairs checked.
- Same campaign verifier on harvested `work/blocks/d3_M31.json` and `d4_M105.json`
  → `outputs/campaign_verifier_w14_blocks.log/.json`: **2/2 verified**.
- Expander self-test: `verify_product_spec.py work/test_single_d4_spec.json --write-json work/test_expanded_d4.json`
  then `tools/pod2_exact.py work/test_expanded_d4.json`: `ok: true`, M=108, d=4, min_sep=1
  (`outputs/test_expander.log`, `outputs/test_expanded_d4_pod2exact.json`).
- `tools/pod2_exact.py work/blocks/d3_M31.json work/blocks/d4_M105.json`
  → `outputs/verify_w14_blocks_pod2exact.json`: both ok.
- `outputs/gap_sensitivity.json`: exact/fraction-based gap analysis and minimal single-factor
  replacement sizes needed to reach each threshold; `outputs/sha256_manifest.json`: hashes.

The explicit small product instance d=7 M=3670 = (d2 lattice M=10) × (d5 seed 367,
x→x/2) is NOT a record claim; it is the end-to-end pipeline validation requested in the
brief (small enough for full exact pairwise verification by both tools).

## Threshold gap analysis / blockers (`outputs/gap_sensitivity.json`)

- Every available block is below baseline rate: d4 108 < 112.785 (needs 113),
  d5 367 < 367.549 (**needs 368 — only +1**), d6 1118 < 1197.785 (needs 1198),
  d7 3686 < 3903.390 (needs 3904), d8 12143 < 12720.527 (needs 12721).
  A product of blocks all below baseline cannot exceed baseline.
- Best-product factor increases needed to reach threshold: d11 ×1.07297, d12 ×1.06056,
  d13 ×1.04913, d14 ×1.04744.
- Keeping other factors fixed, thresholds need: d11 M5≥394 or M6≥1200;
  d12 M5≥390 or M7≥3910; d13 M5≥386 or M8≥12740; d14 M4≥114, or one M5≥385,
  or both d5 blocks ≥376 (equal).
- Even if the d5 seed improved to M=368, the best products (d11 411,424; d12 1,356,448;
  d13 4,468,624; d14 14,625,792) would still be below both threshold and baseline^d.
  Substantially stronger blocks (e.g. record-beating d4/d5/d6/d7/d8 packings) are required.

## Files

- `w06_core.py` — exact block/product/DP helpers, x/2 embedding, exact bound comparisons.
- `lattice_check.py` — exact integer lattice/subgroup r_min tools used in block study.
- `make_and_verify.py` — verifies seeds/harvested blocks, computes best products/specs,
  emits explicit small product witness; writes `outputs/`.
- `verify_product_spec.py` — standalone exact algebraic verifier + deterministic expander
  for compact product specs.
- `submission.json` — final machine-readable submission.
- `outputs/` — all captured logs/JSON/hashes; `work/blocks/` — harvested block copies;
  `work/test_*` — expander self-test artifacts.

## Final wrap-up note

Lead/w13 structural lemma (independently checked by lead): half-grid rounding maps every valid continuous-torus packing in (R/(7/2)Z)^d to a zero-conflict Z_7^d code of the same M, hence M_torus(d) = alpha(C7^{\boxtimes d}) exactly; no continuous-torus product can beat the same-d discrete record. Consistent with the honest verdict above (all products below baseline). Deliverables finalized; no further searches launched.
