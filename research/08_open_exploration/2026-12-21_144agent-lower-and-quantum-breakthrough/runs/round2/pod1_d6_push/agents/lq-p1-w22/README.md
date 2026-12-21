# lq-p1-w22 — Round-2 independent exact verifier & witness audit (Pod 1 d6 push)

**Agent:** `lq-p1-w22` · **Pod:** `pod1_d6_push` · **Task:** `task-29` · **Tree:** `tree-cf3b9aaf4be9b9c1`
**Round:** Round 2 (R2-1 audit role) · **Status:** audit only — this directory claims **no record**.

**Certified baseline:** `Theta(C7) >= 3.2588407547461085`. Exact rational thresholds
reproduced by `Fraction(M) > Fraction("3.2588407547461085") ** d`:

| d | minimal M to beat certified baseline | Round-2 starting size | intermediate-only range |
|---:|---:|---:|---|
| 5 | **368** | 367 | — (M=368 already beats baseline) |
| 6 | **1198** | 1120 | **1121..1197 are intermediate record only, NOT certified-baseline improvements** |

For d6, any verified `1121 <= M <= 1197` exceeds the Round-2 start M=1120 but is
**not** a certified-baseline improvement; only `M >= 1198` qualifies.

**Read-only inputs:**
- `runs/round2/pod1_d6_push/START_d6_M1120.json` (starting witness; SHA-256 `ed86c4fe…ffa0d7`),
- every `witness_*.json` found under `runs/round2/pod1_d6_push/agents/` (all agents, read-only).

**Write scope:** only `runs/round2/pod1_d6_push/agents/lq-p1-w22/`.

---

## 1. Files and scripts

| File | Purpose |
|---|---|
| `verify_witness.py` | Exact core verifier (adapted from Round 1): format validation, M1 big-integer 7^d-bit bitmask, M2 direct cyclic-coordinate/Chebyshev pairwise test (exact int64), d>10 fallback, SHA-256, exact rational baseline inequality, self-tests. |
| `audit_round2.py` | Round-2 orchestrator: verifies the START witness and every `agents/**/witness_*.json`; records format/d/claimed_M/distinct/in-range, both exact methods, SHA-256, exact baseline threshold, Round-2 class (start / intermediate / certified-baseline improvement), witness_id uniqueness/content-consistency, START comparison, and embeds shared Pod-6 results. Maintains `verified_report_round2.json`, `start_verification.json`, `scan_history_round2.json`. |
| `pod6_audit.py` | Invokes the shared Pod-6 verifier `checks/verify_lower_and_quantum.py --witness PATH --json-out …` on START + every witness file; writes `pod6_verifier_results.json`, per-witness JSON in `pod6_verifier/`, stdout in `pod6_stdout/`. |
| `poll_round2.sh` | Bounded polling loop used to re-run `pod6_audit.py` and `audit_round2.py` repeatedly as workers save witnesses; appends to `poll_log.txt` and writes numbered `scan_output_round2_<scan_index>.txt`. |
| `make_summary.py` | Assembles `output.json` (compact machine-readable summary). |
| `selftest_output.txt`, `selftest_result.json` | Core verifier self-test: **80 checks, 0 failures** (passing fixtures + intentional near-conflict / wrap-around / duplicate / malformed / d=11 fallback / real-seed mutation). |
| `verified_report_round2.json` | Latest full independent audit report (all records + scan history + Pod-6 embedding). |
| `start_verification.json` | Latest standalone START witness verification record. |
| `scan_history_round2.json` | Append-only scan summaries (one per scan). |
| `pod6_verifier_results.json` | Summary of shared Pod-6 verifier invocations (exit codes, accepted, SHA-256 match, failed checks). |
| `scan_output_round2_*.txt`, `poll_log.txt`, `pod6_audit_output.txt` | Captured exact outputs. |
| `output.json`, `output.txt` | Compact summary and concatenated captured output. |

Reproduce from this directory (every Python call uses the pinned interpreter and
environment):

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py --selftest
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod6_audit.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error audit_round2.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_summary.py
```

---

## 2. Exact verification methods (independent)

- **M1 — big-integer bitmask (7^d bits).** Encodes the set as a Python big
  integer with bit index `sum_j x_j 7^j`, builds the union of all open
  neighbourhood offsets `delta in {-1,0,1}^d \ {0}` via cyclic mixed-radix bit
  rotations (`rot_plus`/`rot_minus` from repeating bit masks and integer shifts)
  and a two-state Boolean DP, and checks `(S1 & B) == 0`; distinctness is
  `popcount(B) == len(points)`. No coordinate comparison is used.
- **M2 — direct cyclic-coordinate / Chebyshev pairwise test.** For every pair
  `i < j`, `cyc_k = min(|x_ik - y_ik|, 7 - |x_ik - y_ik|)`; conflict iff
  `max_k cyc_k <= 1`. Exact int64 numpy arithmetic (no floats). Reports
  pairs checked, conflict pairs, minimum Chebyshev distance, first conflicts.
- **Format validation** (`WITNESS_FORMAT.md`): object; non-empty string
  `witness_id`; `kind == "discrete_z7"`; `d` JSON integer 1..16;
  `claimed_M` non-negative JSON int == `len(points)`; points length-d lists of
  JSON integers (no bool/float/string) in `[0,6]^d`; distinct points.
- **SHA-256** of each witness file is recorded and compared to Pod-6's reported
  witness SHA-256.
- **Exact baseline threshold:** `Fraction(M) > Fraction("3.2588407547461085") ** d`
  (d6: M >= 1198; d5: M >= 368). `certified_baseline_improvement` requires a
  format-valid, both-methods-verified witness AND the exact inequality.
- **witness_id uniqueness:** ids are grouped across START + all scanned files.
  A repeated id with identical canonical point set is a byte/record duplicate of
  the same witness (`duplicate_same_content`, content-consistent, allowed); a
  repeated id attached to different content is a **collision**, flagged
  `witness_id_collision_different_content` and `unique_witness_id_ok=false`
  (so `audit_pass=false`). Different ids sharing one canonical point set are
  reported as `same_content_different_ids` aliases. Every distinct new record
  should carry a unique witness_id.

---

## 3. Results

### 3.1 Final scan (index 16)

**Scan index 16 — generated `2026-12-21T04:23:51Z`, completed `04:23:52Z`.**
Polling covered **16 scans from `2026-12-21T04:02:50Z` to `04:23:51Z`**
(`scan_history_round2.json`); scan 1 already saw both baseline-copy witness
files, and every later scan reported `new_files_since_previous_scan = []` and
`changed_files_since_previous_scan = []`. No new d6/d5 record witness appeared
during the polling window.

**Final totals:** START + **2** `agents/**/witness_*.json` = **3 records**;
**3 PASS / 0 FAIL** by both independent exact methods; **3 audit PASS / 0
audit FAIL**; Pod-6 shared verifier **3 accepted / 0 failed**; 3 distinct
witness_ids, 2 distinct canonical point sets, no id collision with different
content.

| file (relative to campaign root) | witness_id | d | claimed M | independent exact result | M1 bitmask / M2 direct | SHA-256 of file | threshold & exact inequality | Round-2 class | shared Pod-6 verifier |
|---|---|---:|---:|---|---|---|---|---|---|
| `runs/round2/pod1_d6_push/START_d6_M1120.json` | `lq-p1-w09-d6-M1120-lns-v1` | 6 | 1,120 | **PASS** | M1 pass (117,649 bits, distinct 1,120, overlap 0); M2 pass (0 conflicts / 626,640 pairs; min Cheb 2) | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | d6 threshold 1,198; `Fraction(1120)>baseline^6` **false** | equals starting record; **not** an improvement | accepted, `status=verified`, exit 0, sha match |
| `runs/round2/pod1_d6_push/agents/lq-p1-w03/witness_d5_M367_seed_baseline.json` | `pod1-d5-M367-lq-p1-w03-seed-baseline` | 5 | 367 | **PASS** | M1 pass (16,807 bits, distinct 367, overlap 0); M2 pass (0 conflicts / 67,161 pairs; min Cheb 2) | `56a691427905dd52fe56e4e41c7edc269d114e179a68ad03f0ce7083f706b29f` | d5 threshold 368; `Fraction(367)>baseline^5` **false** | equals d5 starting record; **not** an improvement | accepted, `status=verified`, exit 0, sha match |
| `runs/round2/pod1_d6_push/agents/lq-p1-w18/witness_d6_M1120.json` | `lq-p1-w18-d6-M1120-fiber-lns` | 6 | 1,120 | **PASS** | M1 pass (117,649 bits, distinct 1,120, overlap 0); M2 pass (0 conflicts / 626,640 pairs; min Cheb 2) | `f54ff93749b5884028edea14ae9497ef6084ab133882c82d8762bc92b0495074` | d6 threshold 1,198; `Fraction(1120)>baseline^6` **false** | equals starting record; **not** an improvement | accepted, `status=verified`, exit 0, sha match |

All three are format-valid `discrete_z7` witnesses: `d=5,6`, `claimed_M ==
len(points)`, all points distinct integer vectors in `[0,6]^d`, and zero
conflicts under both exact methods. The w18 d6 witness differs from START in
file bytes (different SHA-256, `source`/metadata formatting) but has the
**same canonical point set** (canonical point-set SHA-256
`83ae7809414c252f03ebc6c9efc428524c933274aaf36b861ed3f9ff02806f5e`); this is
reported as a same-content/different-id alias, not an id collision.

**Shared Pod-6 verifier:** `checks/verify_lower_and_quantum.py` version
**1.1.0**, SHA-256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`;
all 3 invocations exited 0 with `ok=true`, `accepted=true`, `status=verified`,
reported SHA-256 equal to the audit SHA-256, `beats_certified_baseline=false`,
no failed checks.

**No failures; no new record.** During all 16 scans there was no d6 witness
with `M >= 1121` and no d5 witness with `M >= 368`. Best verified sizes remain
d6 **M=1120** (equal to START) and d5 **M=367**; neither is a
certified-baseline improvement.

---

## 4. Shared Pod-6 verifier invocation

For every file (START + each `agents/**/witness_*.json`) we invoke, from the
campaign root and with the pinned interpreter:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness <file> --json-out <this dir>/pod6_verifier/<slug>.json
```

Results (exit code, `ok`, `accepted`, `status`, reported SHA-256 vs our SHA-256,
`beats_certified_baseline`, failed checks) are recorded per invocation in
`pod6_verifier_results.json` and attached to each record as
`shared_pod6_verifier` in `verified_report_round2.json`. The shared verifier
version and its SHA-256 are recorded in `pod6_verifier_results.json`.

---

## 5. Audit facts vs. claims

**Audit facts:** exact two-method verification results, SHA-256 values,
format/range/distinctness, exact rational threshold classification, witness_id
content-consistency, and shared Pod-6 verifier outcomes for the files present
at each scan timestamp. Scan history records repeated polling as workers saved
files.

**No claim:** this directory constructs no new witness, claims no record, makes
no optimality statement, and proposes no upper-bound/spectral point. Every
`certified_baseline_improvement` flag is attributed to an explicit verified
file and only when the exact rational inequality holds.
