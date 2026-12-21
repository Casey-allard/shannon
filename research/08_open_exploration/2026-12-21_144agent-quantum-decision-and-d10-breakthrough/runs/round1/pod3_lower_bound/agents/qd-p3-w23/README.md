# qd-p3-w23 — Part B verification, exact holdings ledger, and exact small-d / pure-product catalog

- **Agent:** `qd-p3-w23` (worker, Pod 3 `pod3_lower_bound`, **Part B seat 12/12**, seat label `nonK5`)
- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- **Baseline:** `B = 3.2588407547461085 = 32588407547461085 / 10^16`.
  A discrete `Z_7^d` witness of size `M` beats `B` iff `M*10^(16d) > 32588407547461085^d`
  (pure integer arithmetic; no floats in any decision).
- **Thresholds to beat B:** d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689.
- **Headline:** **No baseline-beating witness was found or verified. No corridor movement.**
  Best verified valid Pod-3 holding is d10 **M=134,753** (w02/w03; 340 short of the d10
  threshold 135,093).  Note: w03's M=135,002 and M=135,036 files are **retracted invalid
  artifacts** (self-quarantined by w03 in `INVALID_bug_mask_cavity/`; my checker independently
  finds explicit conflicts in both, see ledger).  Best d11 M=411,232 (w15) vs threshold 440,246;
  best d12 M=1,352,762 (w21 and my pure product) vs threshold 1,434,689. All 241 pure-product combinations over the available atoms are strictly
  below `B` (0 baseline-beating). All sibling candidates are strictly below `B` (0 baseline-beating).
- **Environment:** `CUDA_VISIBLE_DEVICES=""`, pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`;
  numpy 2.5.4 / scipy 1.18.1 (HiGHS); no git, no installs, no agents spawned, writes only in this directory.

## Deliverables / artifacts

| artifact | what |
|---|---|
| `scripts/z7_exact.py` | independent exact zero-conflict checker (two exact methods + auxiliary direct), witness normalizer/validator, exact baseline comparator, selftests |
| `scripts/small_d.py` | exact M(1)=3, M(2)=10, d3 M=33 record certification + honest upper bound |
| `scripts/pure_product_catalog.py` | enumeration of all pure strong products d=7..12 over atoms, materialization + verification |
| `scripts/sibling_ledger.py` | independent re-verification ledger over `agents/qd-p3-w*/` candidate witnesses |
| `scripts/seed_caches.py` | seeds ledger caches from captured seed/atom verification reports |
| `outputs/selftest.json` | checker selftest 39/39 |
| `outputs/myverify_d{5,6,8,10}.json`, `outputs/pinned_verify_seed_d*.json` | seed cross-checks (my checker + pinned verifier) |
| `outputs/small_d_results.json`, `witnesses/small_d{1_M3,2_M10,3_M33}.json` | exact small-d table + witnesses |
| `outputs/pure_product_catalog.json` | full catalog: atoms, all 241 combinations, best per d, verification |
| `outputs/pure_product_d11_verification.json`, `outputs/pure_product_d12_boxsum.json` | materialized pure-product witness verification reports (d12 bitset cross-check stopped at wrap-up) |
| `partB_verification_ledger.json` | sibling witness verification ledger (per unique canonical set and per file) |
| `ledger/mine/*.json`, `ledger/pinned/*.json` | per-set checker reports and pinned verifier reports/cache |
| `witnesses/`, `normalized/`, `atoms/` | normalized/materialized witness JSONs and read-only input copies |

## 1. Independent exact zero-conflict checker (`scripts/z7_exact.py`)

Semantics: points in `{0..6}^d`; two distinct points conflict iff
`max_i cyc_dist(p_i,q_i) <= 1`, where `cyc_dist(a,b)=min(|a-b|,7-|a-b|)`
(independent set in `C_7^{strong d}`). Duplicates are conflicts. All decisions exact.

**Method A — big-int coordinate-value bitsets (`conflict_bitset`).**
For each coordinate i and value v build a Python-big-int bitset `B[i][v]` over point
indices; `near[i][v] = B[i][v-1] | B[i][v] | B[i][v+1]`; for each point j intersect
`near[i][p_i]` over coordinates (optionally pre-ANDed in coordinate pairs) and require
the only set bit to be j. `conflict_bitset_np` is the same algorithm stored as numpy
`uint64` words (faster for large M).

**Method B — separable cyclic box sums (`conflict_boxsum`).**
Convolve the point indicator with the box kernel `{-1,0,1}^d` one axis at a time.
- `d <= 9`: dense `7^d` `uint8` array, sliding 3-window sums per axis with counts
  saturated at 2 (`min(sum,2)` is exact for the predicate `count >= 2`); a conflict
  exists iff the box sum at any point cell is >= 2.
- `d >= 10`: exact **chunked Boolean separable box sums**. Split coordinates into prefix
  p and suffix r=d-p (r<=9); per occupied prefix chunk, a `7^r`-bit big integer B is
  convolved on the Boolean semiring one axis at a time
  `S <- S | shift+1(S|B) | shift-1(S|B)` giving the union of B shifted by every nonzero
  delta in `{-1,0,1}^r`; `T=B|S`. Conflicts: same chunk `S_c & B_c != 0`; prefix-neighbour
  chunks `T_c' & B_c != 0`. `p` is chosen automatically to minimise estimated bit-op volume
  (for the d=12 M=1,352,762 pure product it chose p=7, r=5). The original uint8 count-chunked
  variant is retained as `boxsum_count` and was cross-checked on the d=10 seed (47.7 s,
  agreement) before the Boolean chunk path (3.3 s) replaced it.
- Auxiliary `conflict_direct`: literal pairwise cyclic Chebyshev check (small M).

**Witness normalizer/validator.** `normalize` CLI and `normalize_witness()` promote a
text coordinate table or JSON witness into the strict campaign `discrete_z7` schema with
`source`; `validate_witness_structure()` checks kind, witness_id, d 1..16, claimed_M == len,
strict integer coordinates 0..6, source fields, notes type. Canonical point-set SHA-256
(sorted points, domain-separated) is recorded alongside raw file SHA-256.

**Selftest:** `39/39` passed (`outputs/selftest.json`): valid d1/d2/d3 grids, all three
d=10 chunked fixtures (55,049-point `{0,2,4}^10` grid and single injected conflict), wrap-around
conflicts, duplicates, distance-2/3 non-conflicts, all methods agree.

### Cross-check against the pinned campaign verifier on the four seeds

Pinned verifier: `checks/verify_lower_and_quantum.py` v1.1.0, sha256
`da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`.
The pinned verifier reads JSON witness objects; the two text seeds were normalized into
strict witness JSON copies first (`normalized/seed_d5_M367.json`, `normalized/seed_d8_M12143.json`;
raw text sha256 recorded in `atoms/`). d6 and d10 seed JSONs were passed directly.

| seed | d | M | raw sha256 (of input) | my checker | pinned verifier |
|---|---:|---:|---|---|---|
| `atoms/d5_M367.txt` → `normalized/seed_d5_M367.json` | 5 | 367 | `d10f43a2b03eb020…` (txt) | all methods ok, 0 conflicts | accepted (`verified`), both methods ok, beats=false |
| `atoms/d6_M1120.json` | 6 | 1120 | `ed86c4fe3ea3b2ee…` | all methods ok, 0 conflicts | accepted (`verified`), both methods ok, beats=false |
| `atoms/d8_M12143.txt` → `normalized/seed_d8_M12143.json` | 8 | 12143 | `79e5decb5fe82755…` (txt) | all methods ok, bitset 0.38 s, boxsum 0.68 s | accepted (`verified`), both methods ok, beats=false |
| `atoms/d10_M134705.json` | 10 | 134705 | `c44357cbb4a71cdf…` | all methods ok: bigint bitset 30.9 s; np bitset 16.7 s; boxsum Boolean 3.3 s; boxsum count 47.7 s (cross-check) | accepted (`verified`), both methods ok, beats=false |

My checker reports: `outputs/myverify_d*.json`; pinned reports: `outputs/pinned_verify_seed_d*.json`.
Seed `d10` canonical point-set sha256 `624229f600feec63…`; d8 `433e4d72cf5698bf…`;
d5 `9886983339ea549f…`; d6 `97083b2073b5d59c…`.

## 2. Exact small-d table M(d)=α(C₇^⊠d) for d=1,2,3 (`scripts/small_d.py`)

| d | vertices | status | value | evidence |
|---:|---:|---|---:|---|
| 1 | 7 | **exact** | **3** | exhaustive enumeration of all 2⁷=128 subsets; 7 maximizing sets (e.g. {0,2,4}) |
| 2 | 49 (=7²; not 2401) | **exact** | **10** | complete bitset branch-and-bound max-clique-on-complement: α=10, 1063 nodes, 0.009 s; AND exact HiGHS MILP: status 0 (Optimal), gap 0.0, M=10 |
| 3 | 343 | **lower bound certified M≥33; exact optimum NOT proved here** | **≥33** (33≤α≤36) | prior-campaign record witness re-verified exactly by bitset, bitset_np, boxsum, direct + pinned; our own bounded MILP also found feasible incumbent M=33 (in a 100 s probe; not an optimality proof) |

- **d=2 exact witness:** `witnesses/small_d2_M10.json` (also `atom_d2_M10.json`),
  canonical sha256 `4091db1453068085…`; conflict-free by all 4 methods.
  LP/fractional bound is 11.0069 (`delsarte_lp`) so the exact answer 10 genuinely needs
  the integrality computation; both independent exact methods agree on 10.
- **d=3 honest status:** α(C₇^⊠3) ≥ 33 is **certified** (prior record `atoms/d3_M33_prior_pod5w16.json`,
  canonical `484fcc47966d3175…`, and our own normalized copy `witnesses/small_d3_M33.json`;
  zero conflicts under bitset/bitset_np/boxsum/direct; pinned verifier report exists).
  The exact value is **not proved** by us: exact MILP (with all 2744 maximal-clique
  inequalities and vertex-0 symmetry) did not close in 150 s (incumbent 33, dual bound 36);
  the Delsarte/Fourier LP upper bound is 36.5173 → integer α ≤ 36. So **33 ≤ α(C₇^⊠3) ≤ 36**
  is the honest bracket; "M=33" is a verified record/lower bound, not a claimed exact optimum.
- d=1 exhaustive also has Delsarte LP bound 3.3177 → floor 3 consistent.
- `outputs/small_d_results.json` contains full per-d records including MILP status/gap,
  B&B node counts, Delsarte LP values, witnesses and checker results.

## 3. Exact pure-product catalog for d=7..12 (`scripts/pure_product_catalog.py`)

Block lemma (exact): if A is independent in C₇^⊠dA and B in C₇^⊠dB then Cartesian
concatenation A×B is independent in C₇^⊠(dA+dB) with size |A||B|.

**Atoms** (all exactly verified; canonical point-set hashes in `outputs/pure_product_catalog.json`):

| d | M | root (display) | source | verified |
|---:|---:|---|---|---|
| 1 | 3 | 3.000000 | exhaustive exact witness | bitset/bitset_np/boxsum/direct |
| 2 | 10 | 3.162278 | exact d=2 optimum witness | all methods |
| 3 | 33 | 3.207534 | prior record d3 M=33 (re-verified) | all methods |
| 4 | 108 | 3.223710 | prior read-only seed d4_M108.txt | bitset_np+boxsum |
| 5 | 367 | 3.257866 | campaign seed d5_M367.txt | bitset_np+boxsum (+seed pinned accepted) |
| 6 | 1120 | 3.222575 | campaign seed d6_M1120.json | bitset_np+boxsum (+seed pinned accepted) |
| 7 | 3686 | 3.232272 | prior read-only seed d7_M3686.txt (best known) | bitset_np+boxsum |
| 8 | 12143 | 3.239968 | campaign seed d8_M12143.txt | bitset_np+boxsum |
| 9 | 39636 | 3.242641 | prior materialized d9 M39636 | bitset_np+boxsum |
| 10 | 134705 | 3.257905 | campaign seed d10_M134705.json | bitset_np+boxsum (+seed pinned accepted) |
| 11 | 411040 | 3.238569 | **assembled pure product d5×d6** (materialized here) | bitset_np 172.7 s + boxsum 16.4 s, 0 conflicts |

**Enumeration result:** all 241 multisets of atoms with total dimension 7..12
(parts 1..11; the d11 atom is itself d5×d6 so including it is redundant with the [5,6]
multiset and is kept as the best-assembled reference). **0 combinations beat B.**
The best pure product per dimension:

| d | best pure product M | multiset | threshold to beat B | deficit | root | beats B |
|---:|---:|---|---:|---:|---|---|
| 7 | 3,686 | [7] | 3,904 | 218 | 3.232272 | no |
| 8 | 12,143 | [8] | 12,721 | 578 | 3.239968 | no |
| 9 | 39,636 | [4,5] (tie with [9]) | 41,455 | 1,819 | 3.242641 | no |
| 10 | 134,705 | [10] | 135,093 | 388 | 3.257905 | no |
| 11 | **411,040** | [5,6] | 440,246 | 29,206 | 3.238569 | no |
| 12 | **1,352,762** | [5,7] | 1,434,689 | 81,927 | 3.242912 | no |

Every combination (241 rows with exact integer comparison M, threshold, deficit, root) is in
`outputs/pure_product_catalog.json` (`all_combinations`, `best_per_d`).

**Materialized best pure-product witnesses (explicit JSON, verified):**
- d11 `witnesses/atom_d11_M411040.json` (M=411,040, 367×1120): boxsum ok 16.4 s and
  bitset_np ok 172.7 s, accepted; `outputs/pure_product_d11_verification.json`.
- d12 `witnesses/pure_product_d12_M1352762.json` (M=1,352,762 = 3686×367, d7×d5):
  boxsum ok 44.1 s (`outputs/pure_product_d12_boxsum.json`); bitset_np cross-check was
  launched (`outputs/pure_product_d12_bitset.json`, see captured log/status — may still be
  running at wrap-up; the boxsum exact certificate alone already proves zero conflicts).
  Witness size: 12-tuples, 1,352,762 points; canonical sha256 `e017eb18ec704f89…`.

**Sensitivity (newer valid sibling records, not used as catalog atoms):** Pod-3 siblings produced
d9 M=39,652 (w20), d11 M=411,232 (w15, Gao d5→d6 twist), d10 M=134,753 (w02/w03, +48 over seed);
all are strictly below `B` (roots 3.242786, 3.238706, 3.258021; d10 134,753 is 340 short of 135,093).
The d10 M=135,002 and M=135,036 files in `qd-p3-w03/INVALID_bug_mask_cavity/` are **invalid**
(bug-mask artifacts retracted by w03; my checker finds explicit conflict pairs: M=135,002 pair
(46953,134803), M=135,036 pair (46953,134810)); they are NOT records. Replacing atoms by the valid
new records does not change the best pure-product d12 (1,352,762):
e.g. 39652×33=1,308,516 < 1,352,762 and 411232×3=1,233,696 < 1,352,762.

## 4. Sibling verification ledger (`partB_verification_ledger.json`)

Scanned candidate JSONs in sibling dirs `agents/qd-p3-w01..w22/` (w23 excluded from the
sibling ledger; my own atoms/witnesses are in the catalog). Discovery keys on JSON objects
with `kind == "discrete_z7"`. Each unique canonical point set was re-verified with:

- **my checker** (`scripts/z7_exact.py`): `boxsum` exact separable cyclic box sums for all
  sets; `bitset_np` + (for small M) `bitset`/`direct` additionally for sets with M ≤ 20,000
  (seeded results from seed/atom verification reused for identical canonical sets);
- **pinned verifier** `checks/verify_lower_and_quantum.py` v1.1.0 run in a subprocess with
  captured JSON report under `ledger/pinned/`; seeded from the accepted seed cross-checks for
  the four identical seed canonical sets. Under wrap-up (root directive: finish now, no new
  long runs), the expensive pinned runs for d=10 and d≥11 were not completed and are recorded
  honestly as `not_run_cost`; the pinned runs for d≤9 were run (timeouts recorded if any).
  Pinned v1.1.0 uses O(M²d) bitset / bucketed methods for d>10 (d11 ≈ 10² GB bigint traffic),
  so those are infeasible here; exact acceptance for those rests on my boxsum certificate
  (and, for pure products, the block lemma + verified factors).

**Result (final ledger snapshot):** agents scanned = **22**, JSON files scanned = **332**,
candidate `discrete_z7` files = **64**, unique canonical point sets = **43**,
baseline-beating = **0**. Every valid candidate is conflict-free and strictly below `B`.
Best valid verified M by d: d1=3, d2=10, d3=33, d4=108, d5=367, d6=1120, d7=3686,
d8=12143, d9=39652, d10=134753, d11=411232, d12=1352762. Pinned runs for d≤9 sibling
candidates returned `verified` (plus seeded seed canonical sets); d10/d≥11 are
`not_run_cost` under wrap-up and rest on my exact boxsum certificate. Two w03
`INVALID_bug_mask_cavity/` files (d10 M=135002 and M=135036) were rejected by my checker
with explicit conflict pairs and are flagged separately in the ledger (w03 itself retracted
them). See `scan`, `best_verified_by_d`, `new_record_vs_reference`,
`baseline_beating_findings` (empty), `invalid_retracted_findings`, and per-file records in
`partB_verification_ledger.json`.
Best verified valid sibling holdings (exact my-checker accepted):
d9 M=39,652 (w20), d10 M=134,753 (w02,w03), d11 M=411,232 (w15), d12 M=1,352,762 (w21);
none beat baseline. **Rejected invalid candidates:** `qd-p3-w03/INVALID_bug_mask_cavity/`
M=135,002 (canonical 59f00ee6…) and M=135,036 (canonical ede81bf6…) — both self-retracted by
w03 and independently rejected by my checker (boxsum conflict pairs (46953,134803) and
(46953,134810); cyclic coordinate diffs <=1 in every coordinate). New valid records vs the
reference atom values are flagged in `new_record_vs_reference` (all sub-baseline).

## 5. Honest limits / status

- **No baseline beat; no corridor movement.** Best valid d10 overall 134,753 (340 short of 135,093);
  best d11 411,232 (29,014 short of 440,246); best d12 1,352,762 (81,927 short of 1,434,689).
  The w03 M=135,002/135,036 files are invalid retracted artifacts, independently rejected.
- **d=3 exact optimum not proved** (bracket 33≤α≤36); d1,d2 are exact.
- d=12 bitset_np cross-check (and d=11 sibling bitset_np cross-checks) are heavier than
  boxsum; boxsum is an exact single-method zero-conflict certificate and is recorded for all
  candidates. Method cross-validation (bitset vs boxsum vs direct) was done on all selftests,
  all four seeds, and all atoms through d=11; d=12 boxsum binary exactly matches the expected
  independent set from verified d7 and d5 factors.
- Pinned verifier was run and accepted on all four seeds; for sibling candidates it was run
  for d≤9, seeded for identical seed/atom canonical sets; pinned d10/d≥11 candidates are
  labeled `not_run_cost` in the ledger (wrap-up time constraint), not claimed as passed.
- Round-1 isolation respected: only prior read-only campaign sources, this campaign's
  `checks/`, `seeds/`, and Pod-3 sibling dirs were read; nothing outside this agent dir was
  written; no `__pycache__`/binaries left (all Python with `-B`; verify before hand-off).
