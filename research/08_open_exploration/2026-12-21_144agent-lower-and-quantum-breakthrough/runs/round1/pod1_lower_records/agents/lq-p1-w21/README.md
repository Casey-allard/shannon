# lq-p1-w21 — explicit algebraic / coset / product constructions (d=5..8)

Direct worker `lq-p1-w21` in Pod 1 (lower-bound records), 2026-12-21 campaign.
Working dir: `runs/round1/pod1_lower_records/agents/lq-p1-w21/`.
All Python was run with the pinned prefix:
`CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>.py`
No `__pycache__`/`.pyc`, no compiled artifacts, no writes outside this dir.
`tmp/` was removed (empty).

## Headline result (exact, two-method verified)

**No explicit algebraic / coset-union / product construction found here beats
any record seed, and none reaches the certified-baseline threshold.** Therefore
**no `witness_*.json` is written** and no record is claimed. All sizes below
are exact `0`-conflict constructions verified independently by (i) split-half
big-integer bitmask and (ii) direct cyclic-coordinate pairwise integer test
(`w21_common.verify`, both `ok=true`).

| d | seed M | best algebraic M found here | construction | beats seed? | beats certified baseline? |
|---:|---:|---:|---|---|---|
| 5 | 367 | **343** | linear code k=3 (r=2) and coset-union lift r=3 α=7 | no (343 < 367) | no |
| 6 | 1,118 | **1,101** | product seed_d5 (367) × A1 (3) | no | no |
| 7 | 3,686 | **3,670** | product seed_d5 (367) × A2 (10) | no | no |
| 8 | 12,143 | **12,111** | product seed_d5 (367) × A3 (33) | no | no |

Certified baseline `3.2588407547461085`; thresholds 368 / 1198 / 3904 / 12721
(d=5..8). All four best algebraic constructions are below the current seeds
and below the baseline thresholds; exact rates are
`343^(1/5)=3.214095849716`, `1101^(1/6)=3.213398252425`,
`3670^(1/7)=3.230263938885`, `12111^(1/8)=3.238899709160`.

## Seed re-verification (`01_seed_baseline.py` → `seed_baseline.json`)

Read-only seeds were parsed and verified by both exact methods; all pass
(matching README SHA-256 prefixes):

| d | M | rate | 0-conflict (2 methods) |
|---:|---:|---|---|
| 4 | 108 | 3.223709795471 | yes |
| 5 | 367 | 3.257865966784 | yes |
| 6 | 1,118 | 3.221614964573 | yes |
| 7 | 3,686 | 3.232272032089 | yes |
| 8 | 12,143 | 3.239968212767 | yes |

(None of the seeds themselves beats the certified baseline.)

## Explicit constructions verified in `05_construction_tables.py`
→ `construction_tables.json`, `construction_tables.output.txt`

Factors (all two-method verified): `A1` d=1 M=3 (`{0,2,4}`), `A2` d=2 M=10
(found by bitset ILS; α(C7²)=10), `A3` d=3 M=33 (`small_A3_M33.json`, found
by bitset ILS; α(C7³)=33).  Seeds d=4..8 as above.

### Cartesian products (product of independent sets is independent)
- d=5: `seed_d4 × A1 = 108×3 = 324` (verified).
- d=6: `seed_d5 × A1 = 1101` (verified, best); `seed_d4 × A2 = 1080`.
- d=7: `seed_d5 × A2 = 3670` (verified, best); `seed_d4 × A3 = 3564`;
  `seed_d6 × A1 = 3354`.
- d=8: `seed_d5 × A3 = 12111` (verified, best); `seed_d4 × seed_d4 = 11664`;
  `seed_d6 × A2 = 11180`; `seed_d7 × A1 = 11058`.
  (Non-best products are guaranteed independent by the Cartesian-product
  property from two-method-verified factors; only the best per d was lifted
  and re-verified pair-by-pair to keep runtime short.)

### Linear codes `C = ker M ≤ F7^d` with `C ∩ {-1,0,1}^d = {0}`
Random search for a parity-check matrix `M` (r×d) whose signed-cube image `D`
has trivial zero representation; explicit `M`, kernel basis and verification
are in `construction_tables.json`:
- d=5: r=2, k=3, **M=343** (138 trials).
- d=6: r=3, k=3, **M=343** (5 trials).
- d=7: r=3, k=4, **M=2401** (91 trials).
- d=8: r=4, k=4, **M=2401** (2 trials).
All are two-method verified 0-conflict.  (These are below the seeds.)

### Coset-union constructions in d=5 (explicit lift verified)
For `M: F7^5 → F7^r`, H=ker M, D=M({-1,0,1}^5).  A union of cosets
`M^{-1}(S)` is independent iff H∩B⁵={0} and `(S−S) ∩ (D\{0}) = ∅`;
size `|S|·7^{5-r}`.
- r=3 (dim H=2, factor 49): saved best quotient matrix
  `eval_d5_r3_absD122.json` (`|D|=122`, found by `02b_survey_D.py` annealing)
  with bitset ILS found `α=7` → **M=343**, lifted and two-method verified.
- r=4 (dim H=1, factor 7): saved best quotient matrix
  `coset_search_d5_r4_qtest.json` sample 2 (`|D|=218`) with `α=40` →
  **M=280**, lifted and two-method verified.
- Other saved r=4 quotient ILS runs gave α=39 → M=273 (`|D|=242`); the
  minimum-`|D|` r=4 matrix (`|D|=188`) ILS gave α=31 → M=217
  (`eval_d5_r4_absD188.json`). No r=3/4 quotient reached α=8/53, i.e. nothing
  near the d=5 seed.

### Negative / search-bounded evidence on d=5 quotient maps
- `02_probe_cosets.py` → `probe_cosets_d5_r3.json`: 12 random r=3 maps,
  `|D|` ∈ [132,210], 9 trivial-zero, greedy α=6 → M=294.
- `02b_survey_D.py` → `survey_D_d5_r3.json`, `survey_D_d5_r4.json`:
  413/600 random r=3 maps trivial-zero, `|D|` min 122 / median 188 / max 228;
  annealing did not go below 122.  289/300 random r=4 maps trivial-zero,
  `|D|` min 188 / median 242 / max 242; annealing did not go below 188.
- `03_coset_search.py` → `coset_search_d5_r3_big.json` (20 maps, α=7 on 2 maps
  → M=343, α=6 on most, max M=343), `coset_search_d5_r3_qtest.json`,
  `coset_search_d5_r4_qtest.json` (α=39,39,40 → M=273,273,280).
- `04_eval_matrix.py` → `eval_d5_r3_absD122.json` (M=343),
  `eval_d5_r4_absD188.json` (M=217).
- `Hoffman` bounds computed on sample quotient graphs were loose
  (e.g. 74.5 for the |D|=122 r=3 graph), so they do not certify optimality;
  the absence of α=8 (r=3) / α≥53 (r=4) is only search-bounded, NOT a proof.
- Quotient ILS on one r=3 sample gave an anomalous α=3 (sample 15 of
  `coset_search_d5_r3_big.json`); treated as an ILS local-minimum artifact,
  not evidence.

## Status / blockers / what was not completed
- Status: **computer-assisted (exact arithmetic)** for all verified sizes and
  the two-method 0-conflict checks; negative "no beat" statements are limited
  to the explicit constructions and the non-exhaustive d=5 quotient samples.
- Blockers (session was restarted once): no time to extend quotient-coset
  searches to d=6..8 or to test structured perturbations/translations of the
  d4 seed / cyclic-orbit families; linear-code and product tables were
  completed for all d=5..8.  No record claim.
- No witness file is produced because no construction beats a seed.

## Files
Scripts (runnable):
- `w21_common.py` — seed parsing, two independent exact conflict verifiers,
  exact baseline comparison, encoding/SHA helpers.
- `w21_coset.py` — quotient-map / connection-set / Cayley adjacency / greedy.
- `w21_search.py` — bitset greedy + ILS (add / 1-1 swap / 2-1 kick).
- `01_seed_baseline.py` — re-verifies all seeds.
- `02_probe_cosets.py` — random quotient probes.
- `02b_survey_D.py` — `|D|` survey + annealing.
- `03_coset_search.py` — random quotient + bitset ILS search.
- `04_eval_matrix.py` — strong ILS on a saved quotient matrix.
- `05_construction_tables.py` — builds and two-method-verifies products,
  linear codes, coset lifts; writes the comparison table.

Captured outputs:
- `seed_baseline.json`, `seed_baseline.output.txt`
- `probe_cosets_d5_r3.json`
- `survey_D_d5_r3.json`, `survey_D_d5_r4.json`
- `coset_search_d5_r3_qtest.json`, `coset_search_d5_r3_big.json`,
  `coset_search_d5_r4_qtest.json`
- `eval_d5_r3_absD122.json`, `eval_d5_r4_absD188.json`
- `small_A3_M33.json`
- `construction_tables.json`, `construction_tables.output.txt`
- `submission.json`, `README.md`

Key SHA-256 (full list reproducible with `shasum -a 256 *.json`):
- `construction_tables.json`: `e6231d5ff1aa580809e1f82ea8de6efba3d229bd1d7f81a76201c02bc2009c98`
- `seed_baseline.json`: `e073b3bd6196c859b0b4b9aa3b5038211ef91ed3740301b08f16fb0bda714189`

## Falsifier
Rerun `01_seed_baseline.py` and `05_construction_tables.py`; any listed
construction failing either exact method, or any size exceeding the seed /
stated table, refutes the corresponding claim.  The search-bounded negative
claim is falsified by an explicit quotient matrix + independent set in
`F7^3` of size 8 (r=3, d=5 → M=392) or `F7^4` of size ≥53 (r=4, d=5 →
M≥371), or an analogous d=6..8 coset-union beat; none was found in the saved
samples.

## Closed-bucket check
Constructive lower-bound witnesses only (explicit integer sets in Z_7^d);
no classical upper-bound engine is proposed or revived, so none of the closed
Buckets 1–37 (nor POD1C / T4-Shearer / P3^d variance floors) is relied on.
