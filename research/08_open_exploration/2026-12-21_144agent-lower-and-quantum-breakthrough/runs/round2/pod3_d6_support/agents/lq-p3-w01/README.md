# lq-p3-w01 — Round-2 exact d=6 base audit, structural census, and threshold comparator

- **Agent:** `lq-p3-w01` (Pod 3, Round-2 reallocation)
- **Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`; tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`
- **Status:** `computer-assisted (exact arithmetic)`
- **Write scope:** only `runs/round2/pod3_d6_support/agents/lq-p3-w01/`
- **Best d=6 M:** no witness >1120 exists in this worker's outputs; best remains the verified base **M=1120** (intermediate only, NOT baseline-beating). M=1120 is 78 below the d=6 baseline-beating threshold **M>=1198**.

## 1. Headline exact audit

| wit | d | M | raw JSON sha256 | Pod1 canonical int64 sha256 (matches embedded `sha256`) | sorted-coords sha256 | both methods | shared verifier |
|---|---:|---:|---|---|---|---|---|
| base M=1120 | 6 | 1120 | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | `19df6ed70adddaea52c4ec6375d16634f441a573ed0b442565efdc17519274a5` | `0c14a1541eb1a22171b913109b818ae034ad2ee85db5b1d0d402bdcc5496057a` | PASS | PASS (`verified`) |
| base M=1119 | 6 | 1119 | `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e` | `6daee8c658c67e20e037c90b8615d16c4c6b0ae53c315163a801a58354e543b7` | `d80522ad618ac2bdbbbbebbd2eee5a0b2029a6089e07463d8e3ac408ae396c6e` | PASS | PASS (`verified`) |
| seed M=1118 | 6 | 1118 | `44dc88356a469f9d3829aad93734e65957ea197ee9f90c79b7a80dadb5d8726a` | `15c18f2242fddeb524ee38868dbfdebd5ddf257b5a5d1edfd45d5ab8c9d54bfb` | `ebe49c42936d07f0c1c94033232f80f1f445960cb7f046fba81491a480e36681` | PASS | n/a (seed input) |

- All three sets are distinct, all coordinates are integers in `[0,6]`, and all are maximal independent sets (`free_vertices = 0`).
- Raw-coordinate provenance files referenced by the witnesses exist in Pod1 assets and match: `lns_s13_M1120.txt` sha256 `ce13803f287b203ff84a5f2087d5d12d730d5fbab5424605596ff329bdcf22c4`, `lns_s12_M1119.txt` sha256 `fcfc9303b594db9a2d580586ad1d1a04a9169c1f4e303345997d16f67a332912`; both parse to exactly the witness point lists in the same order.
- Embedded witness verification claims (`direct`, `bitmask`, `method_iii`) agree with this audit: pairs `626640` (M1120), `625521` (M1119), min cyclic L-infinity distance `2`, conflicts `0`.

### Two independent exact methods

- **Method A (center bitset / closed-neighborhood box):** `S` is a Python big-integer bitset over all `7^6 = 117,649` vertices; for each of the `3^6-1 = 728` nonzero offsets `o in {-1,0,1}^6`, `(shift_o S) & S` must be empty, equivalently `N_closed[x] & S = {x}` for every codeword `x`. M1120: `S.bit_count()=1120`, 728/728 offsets tested, 0 nonempty intersections. M1119: `S.bit_count()=1119`, 728/728 tested, 0 nonempty intersections.
- **Method B (direct cyclic-coordinate pairwise loop):** every unordered pair checked with exact integer cyclic distances `min(|x_i-y_i|, 7-|x_i-y_i|)`; a pair is a conflict iff every coordinate distance <=1. M1120: `626,640` pairs, conflicts `0`, min pairwise cyclic Chebyshev distance `2`, distance histogram `{2: 84994, 3: 541646}`. M1119: `625,521` pairs, conflicts `0`, min distance `2`, distance histogram `{2: 84901, 3: 540620}`. Seed M1118: `624,403` pairs, conflicts `0`, min distance `2`.

## 2. Structural census (d=6)

Full 1D/2D layer histograms and all multiplicity histograms are in `round2_audit.json` (`witnesses[].structural_census`, `seed_d6_M1118.structural_census`).

### Coverage multiplicity / blocker histogram in `Z_7^6`

For each vertex `y`, `c(y)=|S intersect N_closed[y]|` is the number of codewords whose closed radius-1 box blocks `y` (0 free, 1 uniquely dominated, >=2 multiply blocked). Exact totals: all three sets have `free_vertices = 0` and are maximal; sum of histogram counts is `117,649` and weighted sum is `M*729` in every case.

| set | M | free c=0 | c=1 (unique) | c>=2 (multiply blocked) | max c |
|---|---:|---:|---:|---:|---:|
| M1120 | 1120 | 0 | 1358 | 116291 | 19 |
| M1119 | 1119 | 0 | 1346 | 116303 | 20 |
| seed M1118 | 1118 | 0 | 1337 | 116312 | see JSON |

(Full per-`c` counts: M1120 `{1:1358,2:1513,3:4625,4:10158,5:15156,6:19122,7:19910,8:16855,9:12353,10:7992,11:4506,12:2301,13:1052,14:461,15:186,16:58,17:32,18:9,19:2}`; M1119 `{1:1346,2:1420,3:4652,4:10091,5:15107,6:19308,7:20203,8:17178,9:12186,10:7678,11:4343,12:2254,13:1103,14:481,15:186,16:65,17:30,18:14,19:3,20:1}`.)

### Private-neighbor / blocked-neighbor histograms per codeword

For codeword `x`, `p(x) = #{y outside S : N_closed[y] intersect S = {x}}` is its count of private external neighbors; `q(x)=p(x)+1` includes the center. `s(x)=728-p(x)` counts open neighbors shared/blocked by at least one other codeword.

| set | private-neighbor histogram `p -> #codewords` | sum p / mean | min..max p | blocked-open-neighbor histogram `s -> #codewords` | overlap box codewords per codeword min..max |
|---|---|---:|---:|---|---|
| M1120 | `{0:886, 1:230, 2:4}` | 238 / 0.2125 | 0..2 | `{726:4, 727:230, 728:886}` | 136..174 |
| M1119 | `{0:895, 1:222, 2:1, 3:1}` | 227 / 0.2029 | 0..3 | `{725:1, 726:1, 727:222, 728:895}` | 135..176 |
| seed M1118 | `{0:904, 1:209, 2:5}` | 219 / 0.1959 | 0..2 | complement | see JSON |

Invariants checked: `sum_x p(x) = (#vertices with c=1) - M` (M1120: 1358-1120=238; M1119: 1346-1119=227; seed: 1337-1118=219); every center has `c(x)=1`. The "overlapping closed boxes" count is the number of other codewords within cyclic Chebyshev distance <=2 (closed boxes of radius 1 intersect); sum of that histogram is twice the number of pairs at Chebyshev distance 2 (M1120: `169,988 = 2*84,994`; M1119: `169,802 = 2*84,901`).

### 1D layer histograms

Per-axis counts for coordinate values 0..6 (sum over each axis = M; `d*7 = 42` layers):

- **M1120:** axis 0 `[197,145,208,84,213,122,151]` (min 84, max 213); axis 1 `[160,164,160,164,159,153,160]`; axis 2 `[162,158,160,162,157,163,158]`; axis 3 `[154,168,155,164,158,160,161]`; axis 4 `[157,157,165,157,163,157,164]`; axis 5 `[161,158,162,159,162,155,163]`. Only axis 0 is strongly non-uniform; axes 1..5 have layer counts 153..168.
- **M1119:** axis 0 `[221,127,226,84,198,146,117]` (min 84, max 226); axis 1 `[162,161,161,163,158,155,159]`; axis 2 `[164,156,162,160,157,162,158]`; axis 3 `[156,165,157,162,159,160,160]`; axis 4 `[157,156,164,158,162,158,164]`; axis 5 `[164,155,165,159,160,156,160]`. Again only axis 0 is strongly structured; axes 1..5 range 155..165.

### 2D layer histograms

All `C(6,2)=15` coordinate pairs have complete `7x7` count tables in `round2_audit.json`, and every pair's row/column marginals agree exactly with the 1D histograms (`all_marginals_consistent_with_1d = true`; `735` cells total per set).

- **M1120:** all 49 cells are nonzero for 14 of 15 pairs; pair `(0,4)` is the exception with 45/49 nonzero cells (min 0, max 50). Pair `(0,1)` range 7..39; the other non-axis-0 pairs are compact (min 17..21, max 25..31). Pair `(0,4)` has the widest range (0..50).
- **M1119:** pair `(0,4)` has 46/49 nonzero cells (min 0, max 52); all other pairs have 49/49 nonzero. Pair `(0,1)` range 6..39; other non-axis-0 pairs range min 17..21, max 25..29.
- Aggregate cell-count histograms for both sets are in `round2_audit.json`.

## 3. Set intersections (exact)

| pair | intersection | only A | only B | union | Jaccard (exact) | Jaccard decimal |
|---|---:|---:|---:|---:|---:|---:|
| M1120 vs M1119 | 707 | 413 | 412 | 1532 | 707/1532 | 0.461488250653 |
| M1120 vs seed M1118 | 455 | 665 | 663 | 1783 | 455/1783 | 0.255187885586 |
| M1119 vs seed M1118 | 590 | 529 | 528 | 1647 | 590/1647 | 0.358227079539 |

Triple intersection `M1120 ∩ M1119 ∩ seed M1118` = **351** points; union of all three = **1956** points. Neither M1119 nor M1120 is a subset of the other (`only_a`/`only_b` both nonzero); M1119 is closer to the seed (590 common) than M1120 (455 common), consistent with independent LNS trails from M1118. Full exact symmetric-difference point lists are in `round2_audit.json` (`set_intersections`).

## 4. Pure-integer baseline threshold and d=6 M>=1198

Baseline `B = 32588407547461085 / 10^16 = 3.2588407547461085`. Exact rule (no floats/Decimal):

```
M > B^d  <=>  M * 10^(16d) > 32588407547461085^d
```

- `floor(B^6) = 1197`; **the least d=6 integer beating the baseline is M=1198**.
- `1197 * 10^96 <= 32588407547461085^6 < 1198 * 10^96` (exact integers in `d6_threshold_check.json`; `threshold_certified=true`).
- d=6 baseline comparisons: M=1118, 1119, 1120, 1121, 1197 all fail; M=1198 passes. M=1120 is **78 below** M=1198 and is an intermediate integer record only (+2 over seed 1118); M=1119 is +1 over seed. Neither is a certified baseline improvement.
- Display-only: `1198^(1/6)` at 80 digits is `3.25893828573935883849830993553875711026204317648721003344319553444540940442072001` > baseline `3.25884075474610850000...`.

### Comparator CLI

```bash
# any positive integer candidate (M,d)
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_threshold.py --M 1198 --d 6
# explicit d=6 threshold certificate
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_threshold.py --verify-d6-threshold
# selftest
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_threshold.py --selftest
```

The `--M M --d d` output includes `beats_baseline` (pure-integer decision), exact `lhs`/`rhs`/margin, `floor_B_pow_d`, `min_M_to_beat_baseline`, display root, and for d=6 the intermediate/improvement labels. `selftest_exact_threshold.json`: **59/59 passed**.

## 5. Shared campaign verifier

`checks/verify_lower_and_quantum.py` v1.1.0 (sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`) was executed with both witnesses and `--json-out`:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json \
  --witness runs/round2/pod3_d6_support/common/base/witness_d6_M1119.json \
  --json-out .../shared_verifier_report.json
```

Report: `ok=true`, summary `{accepted_as_certificate:2, checked:2, failed:0, passed:2}`; both results `status=verified`, all schema/duplicate/conflict checks true (`conflict_bigint_bitmask`, `conflict_direct_cyclic`, `methods_agree`). Saved as `shared_verifier_report.json` and `shared_verifier_stdout.txt`.

## 6. Scripts, outputs, and commands

| file | purpose |
|---|---|
| `exact_threshold.py` | pure-integer comparator for any `(M,d)`, d=6 threshold certificate, `--selftest` |
| `audit_round2.py` | complete audit: both exact methods, census, intersections, shared verifier invocation, selftest |
| `round2_audit.json` | full exact output (all metadata, hashes, methods, census, intersections, threshold, shared verifier) |
| `d6_threshold_check.json` | exact `1197` vs `1198` d=6 threshold certificate |
| `shared_verifier_report.json`, `shared_verifier_stdout.txt` | shared verifier report and captured stdout |
| `selftest_exact_threshold.json` | 59/59 comparator selftest checks |
| `selftest_round2_audit.json` | 57/57 audit/selftest checks |
| `submission.json` | machine-readable submission index with artifact sha256s |

Reproduce:

```bash
cd runs/round2/pod3_d6_support/agents/lq-p3-w01
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  audit_round2.py --selftest --out selftest_round2_audit.json --quiet
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  audit_round2.py --out round2_audit.json --quiet
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_threshold.py --verify-d6-threshold --out d6_threshold_check.json --quiet
```

`audit_round2.py --selftest`: **57/57 passed** (parser/hash formulas, valid/invalid fixtures through both exact methods, census invariants, intersections, threshold checks, on-disk witness hash checks). No `__pycache__`/`.pyc` created; temp files only under `/tmp`; no files written outside this agent directory.

## 7. Limitations

- No d=6 witness larger than M=1120 was produced or found in this worker's outputs; M=1120 remains an intermediate record only, not a certified baseline improvement.
- Structural census/intersection results are exact finite-d diagnostics, not optimality or asymptotic claims.
- Files under `common/base/`, `seeds/`, Pod1 raw coordinates, and `checks/` were read-only; all writes stayed in this agent directory.
