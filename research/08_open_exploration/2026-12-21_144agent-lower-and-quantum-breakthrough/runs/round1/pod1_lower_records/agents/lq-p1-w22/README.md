# lq-p1-w22 — Independent exact verifier, seed/witness audit, Phi_I void statistics

**Agent:** `lq-p1-w22` (Pod 1, `pod1_lower_records`, 2026-12-21 144-agent campaign)
**Role:** independent audit only. This directory makes **no record claim** and
constructs no new lower-bound witness. Everything below is either an exact
verification fact, a deterministic finite-grid diagnostic, or a clearly-labelled
numerical diagnostic.

**Certified baseline:** `Theta(C7) >= 3.2588407547461085`. All improvement flags
are evaluated with exact rational arithmetic as
`Fraction(M) > Fraction("3.2588407547461085") ** d`.

**Read-only inputs:** `seeds/d{4,5,6,7,8}_M*.txt`. **Read-only scanned inputs:**
`runs/round1/pod1_lower_records/agents/**/witness_*.json` (all Pod-1 agents,
including this one; nothing outside this directory is modified).

---

## 1. Files and reproduction

| File | Purpose |
|---|---|
| `verify_witness.py` | Standalone exact discrete `Z_7^d` witness verifier (two independent exact methods), format validator, SHA-256 + exact baseline flag, self-tests, seed checker, Pod-1 `witness_*.json` scanner. |
| `phi_stats.py` | Exact integer `Phi_I` (indicator kernel) void statistics over `Z_7^d` for seeds d=4..8, plus a clearly-labelled float64 `c1`-weighted Lovász-field diagnostic. |
| `audit_text_candidates.py` | Independent exact audit of explicit text-coordinate candidates (notably `lq-p1-w09/output/lns_s13_M1120.txt`, `lns_s13_M1119.txt`, `lns_s12_M1119.txt`), auto-discovery of coordinate-like dumps in `lq-p1-w09`/`lq-p1-w06`, point-set comparison with `witness_*.json`, and the w06 M=1119 status check. |
| `make_summary.py` | Assembles `output.json` from the JSON artifacts. |
| `run_all.sh` | Re-runs everything with the mandated Python invocation. |
| `selftest_result.json`, `selftest_output.txt` | 80/80 self-tests pass (passing fixtures, near-conflicts, wrap-around conflict, duplicate, malformed format, d=11 fallback, real d=4 seed + near-conflict mutation). |
| `seed_verification.json`, `seeds_output.txt` | Exact two-method verification of all five seed `.txt` files. |
| `phi_stats.json`, `phi_stats_output.txt` | Complete `Phi_I` statistics for seeds d=4..8. |
| `verified_report.json`, `scan_history.json`, `scan_output_*.txt` | Independent audit of every `witness_*.json` found under Pod-1 agent directories (latest scan plus history). |
| `output.json`, `output.txt` | Compact machine-readable summary and concatenated captured console output. |

Reproduce (from this directory):

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --selftest
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --seeds
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --scan-pod1
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error phi_stats.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_text_candidates.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --scan-pod1
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_summary.py
```

(or `bash run_all.sh`, which uses the same invocation and reads only the
read-only inputs listed above).

---

## 2. Exact verifier

Format validation (`WITNESS_FORMAT.md`, discrete `Z_7^d`): top-level object;
`witness_id` non-empty string; `kind == "discrete_z7"`; `d` JSON integer in
`1..16`; `claimed_M` non-negative JSON integer with `claimed_M == len(points)`;
every point a length-`d` list of JSON integers (booleans/floats/strings rejected)
in `[0,6]^d`, all points distinct. `source` is recommended and a warning (not an
error) if absent. A witness `pass`es only if format is valid AND both required
exact methods find 0 conflicts and the required distinctness.

**Method M1 — big-integer bitmask (7^d bits).** Encode `I` as a Python big
integer `B` with `7^d` bits at mixed-radix index `sum_j x_j 7^j`. Cyclic
digit shifts along axis `j` are built from repeating bit masks and integer
shifts (`rot_plus`/`rot_minus`). The union of all **open**-neighbourhood offsets
`delta in {-1,0,1}^d \ {0}` is accumulated with a two-state Boolean DP
(`S0` = all-zero offsets so far, `S1` = at least one non-zero offset so far):
`S1 <- S1 | rot+S1 | rot-S1 | rot+S0 | rot-S0`. A conflict pair exists iff
`(S1 & B) != 0`; distinctness is `popcount(B) == len(points)`. No coordinate
comparison is used.

**Method M2 — direct cyclic-coordinate / Chebyshev pairwise test.** For every
pair `i<j`, `cyc_j = min(|x_ij-y_ij|, 7-|x_ij-y_ij|)`; a pair conflicts iff
`max_j cyc_j <= 1`. Implemented with exact `int64` numpy arithmetic (no floating
point). Reports `pairs_checked`, `conflict_pairs`, minimum Chebyshev distance,
and first conflict examples.

**d > 10 fallback.** A `7^d`-bit big integer is not materialised for `d>10`
(`MAX_BITMASK_D=10`); format still validates up to d=16 and a third exact method
(M3, neighbourhood-index enumeration over `{-1,0,1}^d \ {0}`) is used as the
second method alongside M2. Pod-1 targets are d=5..8, where M1+M2 are used.

**Self-tests:** `80` checks, `0` failures. Includes both passing fixtures and
intentional bad witnesses: near-conflict, cyclic wrap-around-only conflict,
duplicate, claimed_M mismatch, out-of-range coordinate, float/string coordinate,
wrong vector length, d=17, wrong kind, empty witness, d=11 fallback, exact
threshold table d=4..16 (`TARGETS.md` values reproduced), and the real d=4 seed
plus one near-conflicting point `[1,0,0,5]` (both methods fail).

---

## 3. Seed verification (audit facts)

All five seeds are parsed ignoring blank/comment lines, wrapped as in-memory
discrete witnesses, and verified with both exact methods.

| d | M | pairs checked | conflict pairs | min Chebyshev | M1 bitmask | M2 direct | pass |
|---:|---:|---:|---:|---:|---|---|---|
| 4 | 108 | 5,778 | 0 | 2 | pass (2,401 bits) | pass | **PASS** |
| 5 | 367 | 67,161 | 0 | 2 | pass (16,807 bits) | pass | **PASS** |
| 6 | 1,118 | 624,403 | 0 | 2 | pass (117,649 bits) | pass | **PASS** |
| 7 | 3,686 | 6,791,455 | 0 | 2 | pass (823,543 bits) | pass | **PASS** |
| 8 | 12,143 | 73,720,153 | 0 | 2 | pass (5,764,801 bits) | pass | **PASS** |

SHA-256 of the seed files (all match the prefixes in `seeds/README.md`):

- d4: `fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`
- d5: `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`
- d6: `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a`
- d7: `a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a`
- d8: `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`

Baseline flag for all five seeds is `false` (exact rational inequality). The
minimum integer sizes beating the certified baseline are reproduced exactly:
d4 113, d5 **368**, d6 **1198**, d7 **3904**, d8 **12721** (and d9..d16 listed
in `verify_witness.py`/`selftest_result.json` match `TARGETS.md`). In
particular d5 M=367, d6 M=1118, d7 M=3686, d8 M=12143 do **not** beat the
certified baseline; any size above a seed but below these thresholds is an
**intermediate record only** and is labelled as such by the verifier
(`intermediate_record_only` field).

---

## 4. Pod-1 witness audit

The scanner recursively reads only
`runs/round1/pod1_lower_records/agents/**/witness_*.json` (read-only), hashes
each file, independently verifies it with the two exact methods above, and
writes `verified_report.json` (latest full re-scan; includes `relative_path`,
`witness_id`, `d`, `claimed_M`, `pass`, method results, `file_sha256`,
`timestamp_utc`, and the exact `certified_baseline_improvement` flag). Each run
appends a scan summary to `scan_history.json`.

**Scans performed (all times UTC; `scan_history.json` is authoritative):**
scans 1–5 (`02:07:35Z`, `02:11:05Z`, `02:15:16Z`, `02:21:06Z`, `02:23:27Z`)
each found 0 `witness_*.json` files. After the harness-restart recovery pass,
scan 6 (`02:30:31Z`) found 3 witness JSONs (all PASS); scan 7 (`02:40:41Z`)
found 4 (adding the w17 d8 re-verify, all PASS). **Final scan index 8 at
`2026-12-21T02:51:13Z`** (d8 witness check completed at `02:51:49Z`) found
**6 `witness_*.json` files, 6 PASS, 0 FAIL**, and embeds the **3 explicit
text-coordinate candidates, 3 PASS, 0 FAIL**. The 6 witness JSON files have
only **4 unique SHA-256 digests**: the two extra files
(`lq-p1-w09/witness_d6_M1119_lq-p1-w09.json` and
`lq-p1-w09/witness_d6_M1120_lq-p1-w09.json`) are byte-identical copies of
`lq-p1-w09/witness_d6_M1119.json` and `lq-p1-w09/witness_d6_M1120.json`
(identical witness_id and SHA-256), so there are 4 distinct witness files by
content: w03 d5 M=367, w09 d6 M=1119, w09 d6 M=1120, w17 d8 M=12143.

**Witness JSON outcomes at final scan** (both independent exact methods used;
all have 0 conflict pairs and minimum pairwise Chebyshev distance 2):

| witness file (relative to campaign root) | witness_id | d | claimed M | result | exact-method summary | SHA-256 | certified baseline? |
|---|---|---:|---:|---|---|---|---|
| `runs/round1/pod1_lower_records/agents/lq-p1-w03/witness_d5_M367_seed.json` | `pod1-d5-M367-lq-p1-w03-seed-baseline` | 5 | 367 | **PASS** | bitmask pass (16,807 bits, overlap 0); direct pass (0 conflicts in 67,161 pairs) | `56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f` | no — seed copy; threshold 368 |
| `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1119.json` | `lq-p1-w09-d6-M1119-lns-v1` | 6 | 1,119 | **PASS** | bitmask pass (117,649 bits, overlap 0); direct pass (0 conflicts in 625,521 pairs) | `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e` | no — **intermediate record only** (above seed 1,118, below threshold 1,198) |
| `runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1120.json` | `lq-p1-w09-d6-M1120-lns-v1` | 6 | 1,120 | **PASS** | bitmask pass (117,649 bits, overlap 0); direct pass (0 conflicts in 626,640 pairs) | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | no — **intermediate record only** (threshold 1,198) |
| `runs/round1/pod1_lower_records/agents/lq-p1-w17/witness_d8_M12143_baseline_reverified.json` | `lq-p1-w17-d8-M12143-baseline-reverified` | 8 | 12,143 | **PASS** | bitmask pass (5,764,801 bits, overlap 0); direct pass (0 conflicts in 73,720,153 pairs) | `e6f3080976cdf6458d7372b34f629974af54ef7639588fccb2cf50921aef11bc` | no — seed-size baseline re-verify; threshold 12,721 |

All four are format-valid with exact `claimed_M == len(points)`. None is a
certified-baseline improvement (exact rational inequality false for all).
The d6 M=1119 and M=1120 witnesses are **intermediate records only** and must
not be reported as beating the certified baseline (d6 needs M >= 1,198).

**Explicit text-coordinate candidates** (`audit_text_candidates.py`,
`text_candidates_report.json`, embedded in `verified_report.json` as
`text_coordinate_candidates`). The three explicit w09 coordinate files were
independently verified by both exact methods (bitmask 117,649 bits, overlap 0;
direct pairwise), SHA-256 of the text file itself:

| candidate (relative to `agents/`) | d | M | result | min Cheb | pairs | SHA-256 of text file | point-set relation |
|---|---:|---:|---|---:|---:|---|---|
| `lq-p1-w09/output/lns_s13_M1120.txt` | 6 | 1,120 | **PASS** | 2 | 626,640 | `ce13803f287b203ff84a5f2087d5d12d730d5fbab5424605596ff329bdcf22c4` | same point set as `witness_d6_M1120.json`; intermediate only |
| `lq-p1-w09/output/lns_s13_M1119.txt` | 6 | 1,119 | **PASS** | 2 | 625,521 | `adb0a4ad78b46c50053f2cbc4e444d9e1894e024ae9ae7219564b55cdaa5b8e7` | distinct set from both JSON d6 witnesses (intersections 739/644); intermediate only |
| `lq-p1-w09/output/lns_s12_M1119.txt` | 6 | 1,119 | **PASS** | 2 | 625,521 | `fcfc9303b594db9a2d580586ad1d1a04a9169c1f4e303345997d16f67a332912` | same point set as `witness_d6_M1119.json`; intermediate only |

All three text candidates are d=6, format-valid integer coordinates in
`[0,6]^6`, distinct, with exact M matching their filename; all are
intermediate-only (threshold 1,198) and none beats the certified baseline.

**`lq-p1-w06` M=1119 status:** auto-discovery found **0** coordinate-like text
files (>=500 coordinate lines) under `lq-p1-w06` and no file has an M=1119
coordinate dump; only `construct_witness_1119.py` has "1119" in its name. Its
`CORRECTION_NOTE.md` (SHA-256
`0d3b911fd554ea16cee05ac432f5e277d201794314b875e3807c019459839e9f`)
explicitly retracts an earlier stale r=1 M=1119 line (an index-type bug) and
states the corrected scan over r=1..4 gives best gain 0; `construct_witness_1119.py`
independently failed with "no improving 1-for-2 move found". Hence there is no
w06 M=1119 candidate witness to verify; the only M=1119 and M=1120 explicit
coordinates found are the w09 files above.

Any witness found is verified and appears in `witnesses[]`; a
malformed/in-progress JSON file is reported as `pass=false` with its parse
error and SHA-256 rather than silently skipped.

---

## 5. `Phi_I` void statistics for seeds d4..d8

### 5.1 Primary: literal assignment kernel (exact integer)

`K_1(z) = 1` for `z in {-1,0,1} mod 7`, else `0`;
`Phi_I(x) = (1_I * K_1^{otimes d})(x) = |I cap (x + {-1,0,1}^d)|`.
Computed by exact `int32` cyclic box convolutions along all `d` axes (no FFT, no
floats). Exact double-counting identity `sum_x Phi_I(x) = M * 3^d` holds for
every seed. `Phi_I` is integer-valued, so `Phi_I < 0.7` is identical to
`Phi_I = 0`.

| d | M | grid | min | max | mean | Var | q25 | q50 | q75 | q99 | count Phi=0 | count Phi<0.7 | insertable |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 108 | 2,401 | 1 | 9 | 3.6435 | 1.5639 | 3 | 4 | 4 | 6 | 0 | 0 | none |
| 5 | 367 | 16,807 | 1 | 10 | 5.3062 | 2.6282 | 4 | 5 | 6 | 9 | 0 | 0 | none |
| 6 | 1,118 | 117,649 | 1 | 18 | 6.9276 | 5.6566 | 5 | 7 | 8 | 13 | 0 | 0 | none |
| 7 | 3,686 | 823,543 | 1 | 43 | 9.7885 | 19.2293 | 6 | 10 | 12 | 23 | 0 | 0 | none |
| 8 | 12,143 | 5,764,801 | 1 | 55 | 13.8201 | 39.7432 | 9 | 13 | 18 | 31 | 0 | 0 | none |

Full quantile grids (0, 0.1, 1, 5, 10, 25, 50, 75, 90, 95, 99, 99.9, 100 %),
exact value histograms for values 0..10, sums and squared sums are in
`phi_stats.json`.

**Insertable points:** `Phi_I = 0` occurs **0 times** for every seed d=4..8:
every vertex of `Z_7^d` is within cyclic Chebyshev distance <=1 of at least one
seed point (`Phi_I >= 1` everywhere, min = 1, i.e. the closed unit cubes around
the seed points cover the whole torus). Hence **no single insertable point
exists for any of the five seeds**; no coordinate list is produced because the
set is empty. This is a coverage fact about the current seeds only, not a
statement about larger packings.

### 5.2 Secondary diagnostic: `c1`-weighted Lovász field (float64)

`COMMON_BRIEF.md` pairs `Phi_I = 1_I * K_1^{otimes d}` with
`c1 = 1/(2 cos(pi/7))`, and the prior-cycle local Lovász field uses kernel
weights `c1^{H_j}` when coordinate `j` differs by `+-1`. To cover both readings
without conflating them, we also compute

`K_wt(0) = 1`, `K_wt(+-1) = c1` (support `{-1,0,1}`),
`Phi_I^{(0)}(x) = (1_I * K_wt^{otimes d})(x) = sum_{y in I, x-y in {-1,0,1}^d} c1^{Hamming(x,y)}`

in float64 with the same axis convolutions. Exact identities are checked:
`Phi^{(0)} = 1.0` on every seed point (max abs deviation `0.0` for all five),
and `sum_x Phi^{(0)}(x) = M (1+2 c1)^d` with relative error `<= 9.8e-16`.
Numerical classification is unambiguous: the distance of any grid value to the
0.7 threshold is at least `5.79e-5` at d=8 (`2.19e-3` at d=5, `1.28e-4` at
d=6,7), and `count_within_1e-9_of_0p7 = 0` for every seed.

| d | M | min | max | mean | Var | q50 | q99 | count =0 | count <0.7 | min abs gap to 0.7 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 108 | 0.402829 | 1.257405 | 0.891441 | 0.019414 | 0.881723 | 1.170915 | 0 | **162** | 2.45e-3 |
| 5 | 367 | 0.223553 | 1.265766 | 0.913066 | 0.009548 | 0.926001 | 1.105276 | 0 | **512** | 2.19e-3 |
| 6 | 1,118 | 0.094851 | 1.318404 | 0.838388 | 0.018061 | 0.845296 | 1.115702 | 0 | **18,249** | 1.28e-4 |
| 7 | 3,686 | 0.147489 | 1.649212 | 0.833155 | 0.031390 | 0.832296 | 1.195330 | 0 | **170,790** | 1.28e-4 |
| 8 | 12,143 | 0.134488 | 1.748615 | 0.827301 | 0.025617 | 0.835066 | 1.160881 | 0 | **1,153,426** | 5.79e-5 |

In this weighted reading, `Phi=0` still occurs 0 times and its zero set equals
the uncovered set above; `Phi<0.7` identifies **deep interstitial voids** on
the exterior of the seed codes. Deepest-void coordinates, full quantiles and
variances are in `phi_stats.json`; the weighted table is a float64 diagnostic
only (not used for any exact witness claim).

---

## 6. Audit facts vs. claims (explicit separation)

**Audit facts (exact, reproducible above):**
1. All five read-only seeds are valid `discrete_z7` sets with 0 conflicts by
   both independent exact methods, and their SHA-256 hashes match the seed
   README prefixes.
2. Exact rational thresholds to beat the certified baseline are d4 113,
   d5 368, d6 1198, d7 3904, d8 12721 (d9..d16 also reproduced).
3. Final Pod-1 scan (index 8, `2026-12-21T02:51:13Z`) found 6
   `witness_*.json` files (4 unique SHA-256 digests; two byte-identical w09
   copies) and all 6 PASS both exact zero-conflict methods:
   d5 M=367 (w03 seed copy), d6 M=1119 and M=1120 (w09; intermediate only,
   threshold 1198), d8 M=12143 (w17 baseline re-verify). Three explicit w09
   text-coordinate candidates (d6 M=1120, two distinct d6 M=1119 sets) also
   pass both methods; all are intermediate-only. None is a certified-baseline
   improvement. w06 has no M=1119 coordinate file (its stale claim is
   retracted by `CORRECTION_NOTE.md`). This directory claims **no new record**.
4. Exact integer `Phi_I` values and void counts for seeds d4..d8 (Section 5.1);
   the float64 `c1`-weighted field diagnostic (Section 5.2).

**No claim:** no new lower-bound witness, no certified-baseline improvement, no
upper-bound/spectral point, and no statement about closed Buckets 1–37.
