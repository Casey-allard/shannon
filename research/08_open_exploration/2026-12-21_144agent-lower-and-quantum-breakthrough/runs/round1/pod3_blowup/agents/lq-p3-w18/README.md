# lq-p3-w18 — Compact explicit generators, streaming hashes, materialization policy

**Agent:** lq-p3-w18 (direct worker, Pod 3 composition/blow-up engine)
**Timeline:** tree `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3`, shared task `task-24`
**Status:** `computer-assisted (exact arithmetic)` — all constructed lifts verified
exact; **no new lower-bound record** (every product rate is below the certified
baseline, exact integer test; all below vartheta numerically).
**Write scope:** everything is under
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w18/`.

## 0. One-paragraph result

I designed and implemented a canonical `compact_generator` format for strong-product
concatenation lifts of discrete `Z_7^d` independent sets (`C_7^{\boxtimes d}`), with
deterministic lexicographic mixed-radix expansion order, ascending factor coordinate
blocks, streaming point iteration (O(1) product memory), canonical raw-byte point
serialization, exact total count, exact coordinate range, SHA-256 stream hashing and
deterministic sampled digests. I materialized every seed product with total
`M <= 200,000` (4 products: d8 M=11,664; d9 M=39,636; d10 M=120,744; d10 M=134,689) as
compact explicit `WITNESS_FORMAT` JSON, and also materialized the five seed factors
(d4 108, d5 367, d6 1,118, d7 3,686, d8 12,143) as single-seed witnesses. I produced
compact generators for the best seed product in every dimension d=11..20 and for the
prompt-named product 367^4·1118 (true dimension d=26). Every lift is exact independent
by the block lemma over exactly verified factor certificates; materialized witnesses
additionally passed canonical dedup, canonical stream hash equality, full big-integer
bitset scans on all d<=9 materializations (and, in an additional exhaustive-tier run,
also on both d=10 materializations), and deterministic direct cyclic row samples for
all materialized products. **All exact baseline comparisons are false** — pure
strong-product concatenation preserves the geometric-mean rate and cannot exceed the
best factor's rate (here 367^(1/5)=3.257865966783516 < 3.2588407547461085).

## 1. Files

| path | what |
|---|---|
| `scripts/genlib.py` | library: format constants, seed/witness parsing, canonical encoding, streaming `iter_generator_from_factors`, `point_at_index_from_factors`, exact Method A big-int bitsets (full and sampled rows), Method B direct cyclic (full/sampled rows), Method C streaming box-hash, exact baseline arithmetic, `make_generator_object`, `verify_generator`, `materialize...`, `verify_materialized_witness` |
| `scripts/build_all.py` | rebuilds factor witnesses, product generators, materialized witnesses, best-product DP table, `build_output.json` |
| `scripts/verify_all.py` | verifies all factors/generators/materializations + reverse-factor-order checks -> `verification_report.json` |
| `scripts/selftest_genlib.py` | 84 deterministic positive/negative self-tests -> `selftest_output.json` |
| `scripts/cli.py` | Round-2 CLI (`make-generator`, `seed-to-witness`, `info`, `verify`, `verify-witness`, `materialize`, `point`, `slice`, `hash`) |
| `scripts/make_manifest.py` | writes `manifest.json` (sizes + SHA-256 of every file except itself) |
| `generators/` | 15 canonical compact generator JSONs (4 materialized-product generators + 11 large-d generators) |
| `witnesses/` | 9 explicit `WITNESS_FORMAT` JSONs (5 single-seed factors + 4 materialized product lifts) |
| `build_output.json` | captured build metadata, exact baseline arithmetic, best-product table |
| `verification_report.json` | primary verification report of the final scripts (tiered exact/sampled) |
| `verification_report_full_bitset.json` | additional exhaustive-tier run (same artifacts; full Method A big-int bitset scan over all 120,744 and 134,689 d=10 points also passed) |
| `selftest_output.json` | self-test results (84/84) |
| `external_verifier_report.json` | campaign `checks/verify_lower_and_quantum.py` cross-check on 6 small explicit witnesses (6/6 verified) |
| `manifest.json` | sizes/hashes of all files and structured witness/generator list |

All captured outputs are deterministic compact JSON; every script runs with the pinned
interpreter under `-B -W error` (no cache files, no installs, temp fixtures only in `/tmp`).

## 2. Canonical compact generator format (`lq-p3-w18.compact_generator.v1`)

Top-level JSON (canonical: sorted keys, separators `,`/`:`, ASCII, trailing newline):

- `kind: "compact_generator"`, `schema_version`, `generator_id`, `representation: "compact_generator"`, `agent`, `pod`
- `d` (sum of factor dims), `claimed_M` = `total_count` = product of factor sizes (exact integers)
- `factors`: ordered list of `{index, witness_id, sha256, canonical_points_sha256, d, M, path}` (path relative to the generator file)
- `factor_dims`, `factor_sizes`
- `coordinate_block_layout`: `{layout: "ascending_factor_blocks", blocks: [{factor_index, coord_start, coord_end, length}]}`; block j occupies coordinates `[sum_{l<j} d_l, sum_{l<=j} d_l)` in the listed factor order
- `expansion`: canonical constants
  - `order: "lexicographic_cartesian_concatenation"`
  - tuple `(i_0,...,i_{r-1})` with `i_0` most significant / last factor varies fastest,
    `k = sum_j i_j * prod_{l>j} M_l`,
    `P(k) = factor_0[i_0] || ... || factor_{r-1}[i_{r-1}]`
- `canonical_serialization`:
  - `encoding: "raw_bytes_one_byte_per_coordinate"`: point `(x_0,...,x_{d-1})` is exactly `d` raw bytes with byte i = integer `x_i` in 0..6 (not ASCII); stream is `P(0)||...||P(M-1)` with no separators, `total_bytes = d*M`
  - `sha256`: full stream SHA-256 when `M <= 1,500,000`; otherwise `null` with `sha256_status: "sampled_only: ..."` and the exact sampled digests below (full hash remains obtainable via `cli.py hash --full`)
  - `sample_policy`: `deterministic_sample_indices(M, 1000)` = first 250 indices, last 250 indices, 500 evenly spaced indices in `[250, M-251]` (all distinct, sorted; all indices when `M <= 1000`); stored are `sample_count`, `sample_indices_sha256` (SHA-256 of big-endian uint64 index list) and `sample_digest_sha256` (SHA-256 of `uint64_be(index) || raw_point_bytes` over the sorted sample)
- `factor_level_commitment_sha256`: SHA-256 of canonical JSON of factor hashes/ids, d, M, layout, order, encoding (independent of file path and file formatting)
- `coordinate_range`: exact per-coordinate `{min, max}` derived analytically from factor coordinate ranges (blockwise); verified against full stream when streamed
- `baseline`: exact integer comparison block (see §5)
- `source`, `notes`

## 3. Block lemma and exactness

**Block lemma.** If every factor `A_j ⊂ Z_7^{d_j}` is independent in `C_7^{\boxtimes d_j}`,
then `P = {a_0||...||a_{r-1} : a_j ∈ A_j}` is independent in `C_7^{\boxtimes sum d_j}`:
for distinct words pick a block j with `a_j != b_j`; factor independence gives a local
coordinate with cyclic distance ≥ 2; that coordinate of the concatenation has the same
distance. Concatenation is injective on the product, so `|P| = prod |A_j|` exactly.
`block_lemma_check` verifies: factor count, declared vs actual dims/sizes, `d = sum`,
`M = prod`, canonical expansion constants, ascending contiguous block layout, and that
all factor certificates are exact independent. Hence the full-product independence is
an **exact proof for all pairs**, not a sampled claim; it needs no O(M^2) scan.

`genlib.verify_generator` recomputes all of it from the factor files (file sha256,
witness_id, d/M, canonical point hash, exact factor independence), checks the
factor-level commitment, coordinate range, sample digest and declared stream hash, and
streams the product for count / dedup / range / SHA-256 when `M <= 1,500,000`. For
larger M it compares the odometer stream at prefix 500, suffix 500 and at each of the
1000 deterministic sample indices against direct mixed-radix indexing, and verifies
the exact sample digest and factor commitment.

## 4. Explicit materialized witnesses (all exact; all `beats_baseline = false`)

All 9 are explicit `kind: "discrete_z7"` JSON with full `points` lists, integer
coordinates in `[0,6]^d`, compact JSON (no pretty-print), `source.pod="pod3_blowup"`,
`source.agent="lq-p3-w18"`. File names follow `<agent>-discrete_z7-d<D>-M<M>-v1.json`.
Each `source` block records generator id/file sha, canonical stream sha and factor ids.

| witness file (`witnesses/…-v1.json`) | d | M | bytes | sha256 |
|---|---:|---:|---:|---|
| `lq-p3-w18-discrete_z7-d4-M108-v1.json` (seed factor) | 4 | 108 | 1,476 | `05c640626361b4569b24cbb7547a8c0cc80099379a7961818c5b64bbd967a289` |
| `lq-p3-w18-discrete_z7-d5-M367-v1.json` (seed factor) | 5 | 367 | 4,800 | `69c26112fb51f3dfa132ce8a72fdbc01b86cb5bdafdd801a6d4c8e3165fd6203` |
| `lq-p3-w18-discrete_z7-d6-M1118-v1.json` (seed factor) | 6 | 1,118 | 16,052 | `4cb8f96a023df241221cffde32b4c71f980c8ae3cabc0ab5a425650025bb573d` |
| `lq-p3-w18-discrete_z7-d7-M3686-v1.json` (seed factor) | 7 | 3,686 | 59,376 | `976fa8c6c9ae2b4f015ea43e6f47ad2403715b3bd96c89583033d3125bbbe21f` |
| `lq-p3-w18-discrete_z7-d8-M12143-v1.json` (seed factor) | 8 | 12,143 | 218,978 | `469bd78e766a028e1b4cce05639aa24e0d1c54fe654e4067bd1571d03679c456` |
| `lq-p3-w18-discrete_z7-d8-M11664-v1.json` (`108×108`) | 8 | 11,664 | 210,982 | `6bc2cbca9100ffa362cb6de003b92e523efc8dee0ffcf7065b6a48e8cd50ebce` |
| `lq-p3-w18-discrete_z7-d9-M39636-v1.json` (`108×367`) | 9 | 39,636 | 793,750 | `5539221e0df50c84a8d102d0f688331839beaa1cf15f38f9a9d89305e3cedbaa` |
| `lq-p3-w18-discrete_z7-d10-M120744-v1.json` (`108×1118`) | 10 | 120,744 | 2,657,407 | `6e0a9475147acfe92fca76866be896c1301135f4e5a3c785ca34f9ea7308f943` |
| `lq-p3-w18-discrete_z7-d10-M134689-v1.json` (`367×367`) | 10 | 134,689 | 2,964,196 | `8210ee6d25d2b7b5c6c73da887bf58e0b52a1533dd68ebfc444e37e93e40a4e8` |

Materialized product files total 6,626,335 bytes; all nine witnesses total 6,927,017 bytes.
The materialization cap is **strictly 200,000 points** (`MATERIALIZATION_MAX_POINTS`);
`materialize` refuses larger M unless `--max-points` is raised explicitly. There is no
seed product of 3 factors ≤ 200,000 (min `108^3 = 1,259,712`), so these four are all
products in the cap; the five single seeds are listed too as `single_seed_factor`
witnesses / factor certificates.

## 5. Exact baseline comparison (no lift beats the baseline)

Baseline `B = 32588407547461085 / 10^16 = 3.2588407547461085`. Exact beat test:
`M * 10^(16*d) > 32588407547461085^d`, equivalently `M >= floor(B^d)+1 =: T_d`.
Every `baseline` block stores `exact_lhs`, `exact_rhs`, `exact_margin_lhs_minus_rhs`
as decimal strings; the float/Decimal root is numerical context only. All results
below are computed by exact integer arithmetic in `genlib.baseline_exact_info`.

| source | d | M | T_d (min to beat) | M - T_d | exact beat? |
|---|---:|---:|---:|---:|---|
| seed factor d4 | 4 | 108 | 113 | -5 | false |
| seed factor d5 | 5 | 367 | 368 | **-1** | false |
| seed factor d6 | 6 | 1,118 | 1,198 | -80 | false |
| seed factor d7 | 7 | 3,686 | 3,904 | -218 | false |
| seed factor d8 | 8 | 12,143 | 12,721 | -568 | false |
| product d8 (`108^2`) | 8 | 11,664 | 12,721 | -1,057 | false |
| product d9 (`108·367`) | 9 | 39,636 | 41,455 | -1,819 | false |
| product d10 (`108·1118`) | 10 | 120,744 | 135,093 | -14,349 | false |
| product d10 (`367^2`) | 10 | 134,689 | 135,093 | -404 | false |
| product d11 (`367·1118`) | 11 | 410,306 | 440,246 | -29,940 | false |
| product d12 (`367·3686`) | 12 | 1,352,762 | 1,434,689 | -81,927 | false |
| product d13 (`367·12143`) | 13 | 4,456,481 | 4,675,422 | -218,941 | false |
| product d14 (`108·367^2`) | 14 | 14,546,412 | 15,236,456 | -690,044 | false |
| product d15 (`367^3`) | 15 | 49,430,863 | 49,653,182 | -222,319 | false |
| product d16 (`367^2·1118`) | 16 | 150,582,302 | 161,811,813 | -11,229,511 | false |
| product d17 (`367^2·3686`) | 17 | 496,463,654 | 527,318,930 | -30,855,276 | false |
| product d18 (`367^2·12143`) | 18 | 1,635,528,527 | 1,718,448,418 | -82,919,891 | false |
| product d19 (`108·367^3`) | 19 | 5,338,533,204 | 5,600,149,739 | -261,616,535 | false |
| product d20 (`367^4`) | 20 | 18,141,126,721 | 18,249,996,200 | -108,869,479 | false |
| named product d26 (`367^4·1118`) | 26 | 20,281,779,674,078 | 21,859,569,857,257 | -1,577,790,183,179 | false |

Rates of the lifts are geometric means of factor rates; best seed rate is
`367^(1/5) = 3.25786596678351595041247966866` (still < B; shortfall exactly 1 point at
d=5: 367 vs 368). Every product root ≤ that and strictly below vartheta = 3.3176672073940954.
Exact example (d=10, M=134,689): `exact_lhs = 134689·10^160`,
`exact_rhs = 32588407547461085^10 = 1350925...15625` (stores full strings in
`build_output.json`); `exact_margin_lhs_minus_rhs < 0`.

Prompt-label errata recorded in `build_output.json.prompt_label_errata`:
`367^3` is d=15 (M=49,430,863, as stated); `367^4` is **d=20**, not d=16
(367 is the d=5 seed); `367^4·1118` is **d=26**, not d=20 (M=20,281,779,674,078).
The d=16 best seed product is `367^2·1118 = 150,582,302`.

## 6. Compact generators (15 total)

All are `generators/lq-p3-w18-gen-d<D>-M<M>-v1.json`. The four with `materialized=true`
have their explicit witness in `witnesses/` and their canonical stream hash equals the
materialized witness's canonical point hash (asserted). Full-stream SHA-256 at build
and verification time for `M <= 1,500,000`: d8, d9, d10×2, d11, d12. For d13..d20 and
d26, `sha256` is `null` with `sha256_status: sampled_only`; they carry exact sample
digests, factor-level commitment and were verified by prefix/suffix/sample odometer-vs-
index checks plus the exact block lemma.

| generator id | d | M | factors | file bytes | file sha256 | stream hash status |
|---|---:|---:|---|---:|---|---|
| `lq-p3-w18-gen-d8-M11664-v1` | 8 | 11,664 | d4×d4 | 3,481 | `f2e423e4b2625f3756ff236e26ded0a2d3ef9ae1e185e701e81c0c7536b02998` | full `f6fc73fb…af1f` |
| `lq-p3-w18-gen-d9-M39636-v1` | 9 | 39,636 | d4×d5 | 3,532 | `daeb90bc51df04ba6cbc88cd2531311cd71c38a8e923f6dc2c3b81408a11f292` | full `291be209…ca91` |
| `lq-p3-w18-gen-d10-M120744-v1` | 10 | 120,744 | d4×d6 | 3,608 | `cae28cd05a12ac77d798157c2b4e93726adaa2860e4e210cdeb814f514bdc035` | full `3a3d6f92…4efe1` |
| `lq-p3-w18-gen-d10-M134689-v1` | 10 | 134,689 | d5×d5 | 3,598 | `a63b260b15af44943fb9032eb5ae2bf321c0bd0be0b91be2cf4878b5f0a60fbd` | full `fd2590de…2012` |
| `lq-p3-w18-gen-d11-M410306-v1` | 11 | 410,306 | d5×d6 | 3,929 | `2427de7a17fc37ee756fcc129a318383f0fd83dcf861c19f2bf9a7237d8c1c7a` | full `5de6b4c8…28eb` |
| `lq-p3-w18-gen-d12-M1352762-v1` | 12 | 1,352,762 | d5×d7 | 3,992 | `921fcd39988c22ea153c7b056ec56ffe0ae2ebfd0c391e2b93e8e78d5066ee42` | full `6984ef0f…ebc3` |
| `lq-p3-w18-gen-d13-M4456481-v1` | 13 | 4,456,481 | d5×d8 | 4,045 | `d46024156778f438f68374dba0978ddba7abd54cc8dc97e88b8f083c6651de6c` | sampled_only |
| `lq-p3-w18-gen-d14-M14546412-v1` | 14 | 14,546,412 | d4×d5×d5 | 4,507 | `e596ff5979a35817418ae74f516f66c7919dec5a80e0e8eb1ac2c61a40e6340e` | sampled_only |
| `lq-p3-w18-gen-d15-M49430863-v1` | 15 | 49,430,863 | d5^3 | 4,559 | `3a083667c4b6bc896904529533e29e6def001c9e12dc1a56d4aec90a7c287f15` | sampled_only |
| `lq-p3-w18-gen-d16-M150582302-v1` | 16 | 150,582,302 | d5×d5×d6 | 4,634 | `a79190e7db406c362bb6aaf57ddfb3ddaa1a466edefedc74f0f17b823995b5fb` | sampled_only |
| `lq-p3-w18-gen-d17-M496463654-v1` | 17 | 496,463,654 | d5×d5×d7 | 4,684 | `4ba4e8ab192471ec0c444c1136e5c59a46d4d77960e33c038ea70428393dedb1` | sampled_only |
| `lq-p3-w18-gen-d18-M1635528527-v1` | 18 | 1,635,528,527 | d5×d5×d8 | 4,756 | `e54a8b3182466539c5281167861def9cf0a3b0556594b8e751073da4c38a7232` | sampled_only |
| `lq-p3-w18-gen-d19-M5338533204-v1` | 19 | 5,338,533,204 | d4×d5^3 | 5,210 | `b5cd7ccba83ad34f19fc5ca48d94af7ad14fe94eab0e8260df95b17be389530f` | sampled_only |
| `lq-p3-w18-gen-d20-M18141126721-v1` | 20 | 18,141,126,721 | d5^4 | 5,273 | `5d39976a8704b37d84fe56f17ae1651c54c656a29b6b5abd52c2aff8f8e25d50` | sampled_only |
| `lq-p3-w18-gen-d26-M20281779674078-v1` | 26 | 20,281,779,674,078 | d5^4×d6 | 6,154 | `853026d08894915ce6373081d16082a68528090a368a590dd5393a240245c90f` | sampled_only |

Full stream hashes, sample digests, factor ids and exact baseline blocks are in
`build_output.json`, each generator JSON and `manifest.json`. The "best product per
dimension" uses exact integer DP over the 5 seed factors maximizing M (tie-break
lexicographically smaller sorted factor-index multiset); d=1..3 are unreachable.
d=4..8 best are the single seeds (d8 best 12,143 > 108^2=11,664); d=9..20 and d=26 as
in the table above. Total generator bytes: 65,962 (exact sum in `manifest.json`).

## 7. Verification evidence

Pinned command for every run:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`

1. **Factor certificates (5 seed witnesses) — EXACT full.** `verify_all.py`/`genlib`
   checks: structural format, `d`/`claimed_M`/range, distinctness, Method A big-integer
   coordinate-value bitsets over **all** points (intersecting the closed cyclic 3^d box
   membership), Method B direct cyclic Chebyshev over **all pairs** (exact int64 numpy,
   pure-Python fallback), and optional Method C streaming exact box-hash enumeration
   when `M·3^d <= 1,000,000` (ran for d4, d5, d6; skipped for d7/d8, reported). All zero
   conflicts, all `ok=true`, `independent_exact=true`.
2. **Compact generators — EXACT block lemma.** All 15 pass `block_lemma_exact=true`
   over their exact factor certificates (so every point pair of every product is
   certified non-confusable), plus file/factor sha provenance, commitment, range,
   sample digest, and stream checks: full stream SHA-256 recomputed for the 6
   generators with M ≤ 1,500,000 (d8 11,664; d9 39,636; d10 120,744; d10 134,689;
   d11 410,306; d12 1,352,762; count, dedup, min/max range, sample stream==index all
   checked); for d13..d20+d26: prefix 500 + suffix 500 + 1000 deterministic sample
   one-point streams equal direct mixed-radix `point_at_index`, exact digests match.
3. **Materialized products — two-method + exact block lemma.**
   - d8 M=11,664: canonical dedup, Method A full bitsets all 11,664 points, Method B
     direct cyclic **all pairs** (68,018,616 pairs), canonical stream SHA-256 equals
     generator full hash — exact.
   - d9 M=39,636: Method A full bitsets all 39,636 points exact; Method B direct cyclic
     deterministic sampled rows 1000 × 39,635 = 39,635,000 pairs (all pairs involving
     the 1000 sampled points) zero conflicts; dedup, hash equality, block lemma exact.
   - d10 M=120,744 and M=134,689: primary report runs deterministic sampled rows of
     **both** methods (Method A big-int bitset row box checks + Method B direct cyclic):
     1000 sampled rows × 120,743 = 120,743,000 pairs and 1000 × 134,688 = 134,688,000
     pairs, zero conflicts; canonical dedup exact; canonical stream SHA-256 equality
     with the generator; full-product independence exact by the verified block lemma
     over exact factor certificates. The additional exhaustive-tier run
     `verification_report_full_bitset.json` further ran Method A bitset scan over
     **all** 120,744 / 134,689 points (zero conflicts; 180.7s / 252.4s under heavy
     host load) — full bitset exactness on d10 is therefore also on disk. Full O(M^2)
     direct pairwise scan was not run for d9/d10 (pairs = 0.79e9 / 7.3e9 / 9.1e9;
     `3^10·134,689 = 7.95e9` box-cell enumeration also skipped); exact vs sampled is
     labelled in every report field.
4. **Self-tests** (`selftest_genlib.py`): **84/84 pass**, including negative fixtures:
   baseline boundary at all d=5..16 thresholds; conflicting factor pair `(0,1)` found by
   Methods A/B/C; duplicate and out-of-range points rejected; generator built over a
   conflicting factor rejected via block-lemma premise; tampering with factor sha,
   claimed_M, expansion order, stream sha, sample digest, coordinate range and block
   layout each rejected; factor file mutated after generator creation rejected;
   injected adjacent point detected by box-hash and bitsets; materialization refusal
   above 200,000 (`3^12=531,441` fixture) and sampled-mode verification;
   canonical lexicographic order/point_at_index/stream segment checks;
   reverse-order hash sensitivity.
5. **Reverse-factor-order checks** (temp generator files in `/tmp`, never persisted):
   `d4×d5` vs `d5×d4` both valid, stream hashes `291be209…ca91` vs
   `edb3f5d5…80bd` (different block layout); `d4×d6` vs `d6×d4`: `3a3d6f92…4efe1` vs
   `4d409053…077b`; `d5×d5` reversed = same list -> identical hash `fd2590de…2012`.
   (The exhaustive-tier report also includes `d5×d6` vs `d6×d5`: `5de6b4c8…28eb` vs
   `1aa5f445…5052`.) Single-seed factors are independently verified as their own exact
   witnesses (the "single-seed reverse checks"); a single-factor generator identity is
   covered by the self-test (`stream hash == canonical_points_sha256`).
6. **External campaign verifier** (`checks/verify_lower_and_quantum.py` v1.0.0) invoked
   with `--witness` on the five single-seed witnesses plus the explicit d8 M=11,664
   product: **6/6 `ok=true`, `accepted=true`, `status=verified`**, all
   `beats_certified_baseline=false` (`external_verifier_report.json`). The d9/d10
   files were not fed to that script because its Method B is direct O(M^2) numpy; our
   exact tiering above covers them.

## 8. Round-2 CLI (reusable for new Pod 1 / Pod 2 witnesses)

All commands from the agent directory with the pinned environment; any explicit
`discrete_z7` witness JSON (d<=16) can be a factor.

```bash
PY='CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error'
# new factor -> canonical witness (if only seed txt exists: seed-to-witness)
$PY scripts/cli.py seed-to-witness --seed ../../../../../seeds/d5_M367.txt --out /tmp/f.json --id my-seed
# compose 2 or more verified factors (order is canonical)
$PY scripts/cli.py make-generator --id my-lift-d10 --out /tmp/gen.json \
    --factor /tmp/new_d5_witness.json --factor witnesses/lq-p3-w18-discrete_z7-d5-M367-v1.json
$PY scripts/cli.py verify /tmp/gen.json --json-out /tmp/gen_verify.json   # exact block lemma + stream
$PY scripts/cli.py materialize /tmp/gen.json /tmp/witness.json --witness-id my-lift-d10
$PY scripts/cli.py verify-witness /tmp/witness.json --json-out /tmp/wit_verify.json
$PY scripts/cli.py point /tmp/gen.json 12345
$PY scripts/cli.py slice /tmp/gen.json 0 10
$PY scripts/cli.py hash /tmp/gen.json --full
$PY scripts/cli.py info /tmp/gen.json
```

`materialize` refuses `M > 200000` by default (explicit `--max-points N` needed to
override, never silent). `verify` exit code 0 iff all checks pass. `verify-witness`
reports exact vs sampled fields and `exactness_note`.

## 9. Materialization / hash policy summary and limitations

- **Materialize iff `M <= 200,000`** as explicit compact WITNESS_FORMAT JSON; above that
  keep `compact_generator` and label `"representation": "compact_generator"` — never
  pretend a generator is a materialized witness.
- **Streaming**: `iter_generator_from_factors` holds only factor point lists + odometer
  digits; materialization streams into the explicit list only because the output
  format requires it. Canonical raw-byte encoding is fixed-width `d` bytes/point.
- **Full stream SHA-256** computed at build time iff `M <= 1,500,000`; above, generator
  stores `null` + exact sampled digest + factor-level commitment, and `cli.py hash
  --full` can compute the full hash on demand (unbounded, user-requested).
- **Exact vs sampled labels**: every report field carries `exact` / `mode`; d10
  materializations are exact by block lemma + full bitset scan in the additional
  report; direct pairwise is sampled for d9/d10; d13+ generator streams are sampled
  (prefix/suffix/deterministic 1000 points) while independence remains exact by block
  lemma. No float is used for any record or baseline decision.
- **No record claimed**: all rates are below the certified baseline B and below
  vartheta; exact integer inequalities stored. This is a tooling + exact lift witness
  deliverable, not a corridor move.
- **Lesson for Round-2 lifting**: pure concatenation preserves rate (geometric mean
  ≤ max factor rate), so lifting old d4..d8 seeds can never beat B (closest is the
  d5 seed: 367 vs threshold 368, exactly 1 short). A new factor with rate > B (e.g.
  Pod-1 d5 M>=368 or d8 M>=12721, or Pod-2 rational torus packing via the appropriate
  rational lift) can be concatenated with these seeds to get explicit higher-d
  witnesses with the same rate; for a new d5 M=368 itself, `368^2 = 135,424 > 135,093`
  already beats the d=10 threshold. Use `genlib`/`cli.py` to generate, hash, verify
  (block lemma exact + factor certificates) and materialize iff M<=200k.

## 10. Exact commands used

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w18
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_all.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_all.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/selftest_genlib.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_manifest.py
# external cross-check (from campaign root):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness ... --json-out .../external_verifier_report.json
```

`build_all.py` took ~29 s; `verify_all.py` primary tiered run and the exhaustive-tier
run timings are recorded in their JSON reports; `selftest_genlib.py` ~1 s. All writes
stay inside this agent directory; temp files only under `/tmp` and removed.
