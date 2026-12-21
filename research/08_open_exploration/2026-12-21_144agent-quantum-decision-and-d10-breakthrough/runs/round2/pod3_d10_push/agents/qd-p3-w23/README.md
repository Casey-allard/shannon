# qd-p3-w23 — Round 2: independent verification ledger, round-1 best re-audit, coset-claim verification, audit support

- **Agent:** `qd-p3-w23` (Pod 3 `pod3_d10_push`, seat `nonK5`, Round-2 subtask: independent Round-2 verification ledger + audit support)
- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`, Round 2.
- **Write scope:** only `runs/round2/pod3_d10_push/agents/qd-p3-w23/` (Round-1 dirs read-only).
- **Baseline:** `B = 3.2588407547461085 = 32588407547461085/10^16`; witness `(d,M)` beats B iff
  `M*10^(16d) > 32588407547461085^d` (pure integers). d10 threshold = **135,093**.
- **Round-1 state being audited:** valid best d10 **M=134,753** (two distinct canonical point sets:
  w02 canonical-PS raw sha256 `661c3bf2aa8f9778…`, w03 raw sha256 `18da2fd65d855f1a…`) and seed
  **M=134,705** (raw sha256 `c44357cbb4a71cdf…`). Target = 135,093 (+340 over 134,753).
- **Headline:** both 134,753 witnesses and the 134,705 seed re-verified **accepted** by the pinned
  verifier v1.1.0 and by my two exact methods (0 conflicts; all below baseline). The claim that the
  canonical-PS 134,753 witness has **32 first-layer cosets of fiber size 367 with `allowed(c)=16807`**
  under the corrected mask is **independently confirmed** (and the witness is maximal, 0 addable points).
  No valid Round-2 candidate above M=134,753 had appeared at the captured snapshot (watch running /
  ledger updated incrementally; see `ROUND2_verification_ledger.json` for the latest state).
  **No baseline-beating witness was reported to the lead** (none existed in the verified ledger).

## Deliverables

| artifact | content |
|---|---|
| `ROUND2_verification_ledger.json` | independent Round-2 verification ledger over all round2 `discrete_z7` candidate JSONs (unique canonical sets + per-file records; pinned + my checker + baseline + invalid flags + round1 refs) |
| `ROUND2_audit_support.json` | audit-support inventory of round2 agent dirs (submissions/README presence, claimed M, invalid paths, witness files >134753, embedded coset verdict) |
| `scripts/z7_exact.py` | copied independent exact checker (two methods: big-int/numpy bitsets; separable cyclic box sums dense uint8 d≤9 / chunked Boolean d≥10; aux direct) |
| `scripts/round1_ref_verify` equivalents in `scripts/round2_ledger.py` + captured outputs | round-1 best d10 re-verification integrated in ledger (`round1_reference_best_d10`) |
| `scripts/coset_claim_verify.py` | independent exact first-layer coset decomposition + `allowed(c)` / addable computation over Z7^5×Z7^5 |
| `scripts/summarize_coset.py` | coset claim verdict summary + comparison with round1 lead report |
| `scripts/round2_ledger.py` | incremental ledger builder (caches per canonical set under `ledger/`) |
| `scripts/audit_support.py` | audit-support inventory builder |
| `scripts/watch_round2.py` | background watcher: verifies every newly appearing round2 candidate with exact boxsum; writes `outputs/watch_new_candidates.jsonl` and alerts for M>134753 |
| `outputs/pinned_round1ref_*.json` | pinned verifier reports for the three round-1 best d10 witnesses (w02 134753, w03 134753, seed 134705) |
| `outputs/round1ref_*_my.json` | my checker reports (bitset_np + boxsum) for the same three witnesses |
| `outputs/coset_claim_summary.json`, `outputs/witness_d10_M134753_canonicalPS.json`, `outputs/qd-p3-w03-discrete-d10-M134753-v1.json` | coset-claim verification results for both 134753 witnesses |
| `outputs/watch.log`, `outputs/watch_new_candidates.jsonl` | watcher log of newly verified round2 candidates |
| `outputs/round2_ledger_pass*.log`, `ledger/mine/*`, `ledger/pinned/*` | ledger run logs and per-set checker/pinned reports/caches |

## 1. Re-verification of the round-1 best d10 witnesses

All three files were read from the read-only sources; raw SHA-256 matches the lead-provided prefixes;
my checker ran both exact methods; the pinned verifier `checks/verify_lower_and_quantum.py` v1.1.0
(sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`) was run from the campaign
root on each file.

| witness | d | M | raw sha256 | canonical point-set sha256 | my bitset_np | my boxsum | pinned v1.1.0 | beats B |
|---|---:|---:|---|---|---|---|---|---|
| round1 `qd-p3-w02/witness_d10_M134753_canonicalPS.json` | 10 | 134,753 | `661c3bf2aa8f9778…` | `faafd184009b7fbb…` | 0 conflicts (8.5 s) | 0 conflicts (3.2 s) | **accepted / verified**, 0 failed checks, both methods ok | no |
| round1 `qd-p3-w03/qd-p3-w03-discrete-d10-M134753-v1.json` | 10 | 134,753 | `18da2fd65d855f1a…` | `6a8547918d7ec386…` | 0 conflicts (11.3 s) | 0 conflicts (2.3 s) | **accepted / verified**, 0 failed checks, both methods ok | no |
| `seeds/d10_M134705.json` | 10 | 134,705 | `c44357cbb4a71cdf…` | `624229f600feec63…` | 0 conflicts (12.4 s) | 0 conflicts (2.0 s) | **accepted / verified**, 0 failed checks, both methods ok | no |

Exact baseline integer flags: all three `beats_certified_baseline=false`; thresholds 135,093
(deficits 340, 340, 388 respectively). Reports: `outputs/round1ref_{w02,w03,seed134705}_my.json`,
`outputs/pinned_round1ref_{w02_134753,w03_134753,seed134705}.json`.

## 2. Coset-structure claim for d10 M=134753 (corrected masks)

Independent script `scripts/coset_claim_verify.py` decomposes `Z7^10 = Z7^5(first-layer prefix c) ×
Z7^5(inner y)`, builds exact bitsets over the 16,807 inner words, computes closed neighborhoods
`N[F_c]=F_c+{-1,0,1}^5` by exact cyclic sliding-window OR in the 5-dimensional Boolean cube, and:
- `allowed(c) = Z7^5 \ ⋃_{c'∈N(c), c'≠c, occupied} N[F_{c'}]` (neighbours only, as in the lead's
  `analyze_witness.py`/w06 convention);
- `addable(c) = Z7^5 \ ⋃_{c'∈N(c), occupied} N[F_{c'}]` (including own fiber).
Everything is computed with clean 1-D 16,807-bit masks per coset; the Round-1 packed 2-D indexing
`forbidden[W-1] &= mask_last` (which corrupted row 262 = a coset) is not used at all. For reference,
the corrected slice is `forbidden[:, W-1] &= mask_last` (W=263 words, last word's low 7 bits valid).

**Canonical-PS witness (w02, raw sha `661c3bf2…`) — matches the lead's corrected report exactly:**
- occupied first-layer cosets: **710**;
- fiber-size histogram: `{8:335, 19:3, 26:5, 341:5, 348:3, 359:327, 367:32}`;
- allowed(c) histogram (neighbours only): `{8:45, 16:290, 28:3, 43:5, 11619:5, 12531:3, 14123:44, 14414:29, 14636:56, 14981:198, 16807:32}`;
- by fiber size: 8→[8,16], 19→28, 26→43, 341→11619, 348→12531, 359→[14123,14981], **367→16807 (all 32)**;
- **claim:** the 32 cosets with fiber size 367 have `allowed(c)=16807` → **TRUE** (all 32 values equal 16807);
- **maximal:** total single-point-addable = **0** over all 16,807 cosets, 0 cosets with addable points.

**Second 134753 canonical set (w03, raw sha `18da2fd6…`) — distinct point set, claim also holds:**
- occupied cosets 710; fiber histogram `{8:335, 26:8, 341:8, 359:327, 367:32}`;
- allowed histogram `{8:45, 16:290, 43:8, 11619:8, 14123:73, 15013:254, 16807:32}`;
- **the 32 size-367 cosets again all have allowed(c)=16807**; total addable = 0 (maximal).

Verdict JSON: `outputs/coset_claim_summary.json` (`verdict: true`; lead w02 report comparison
`all_32_size367_allowed_eq_16807: true`).

## 3. Round-2 independent verification ledger (`ROUND2_verification_ledger.json`)

Built by `scripts/round2_ledger.py`; incremental caches under `ledger/mine/` and `ledger/pinned/`.
For every JSON under round2 `agents/qd-p3-w01..w22` (and the lead dir `qd-pod3`, flagged) whose
object has `kind=="discrete_z7"`, the ledger records per file and per unique canonical point set:
- raw sha256, bytes, schema validation (`z7_exact.validate_witness_structure`), canonical point-set sha256;
- my exact checker: **boxsum** always (chunked Boolean separable cyclic box sums for d=10), plus
  **bitset_np** for potential records (M>134,753) and small sets; seeded results reused for identical sets;
- pinned verifier subprocess report where feasible: for M>134,753 candidates, and captured pinned
  reports for the identical round-1 reference sets; below-record new candidates recorded
  `pinned_deferred` with my exact boxsum certificate (pinned v1.1.0 at d10 is O(M²d)/bucketed and
  takes minutes per witness);
- exact integer baseline comparison (M, threshold, deficit, beats flag);
- flags: `beats_certified_baseline`, `exceeds_round1_best_134753`, `path_flags` for
  INVALID/rejected/retract/quarantine paths, `invalid_or_retracted` list, `candidates_exceeding_134753`.

**Final captured snapshot (see `scan`):** agents scanned = **23** (qd-p3-w01..w22 + lead qd-pod3),
JSON files scanned = **183**, candidate `discrete_z7` files = **11**, unique canonical point sets = **5**,
all **5 valid**, invalid/retracted = **0**, candidates with M>134,753 = **0**, baseline-beating = **0**.
Best valid round-2 candidate by dimension = d5 367, d6 1120, d10 **134,753** (round-1 reference copies;
all below baseline). The only round-2 candidate witness files captured were input/reference copies
(d10 134,753 w02 canonical sha `faafd184…`, d10 134,753 w03 canonical sha `6a854791…`, d10 134,705 seed
canonical `624229f6…`, d5 367, d6 1120); no sibling produced a new materialized discrete_z7 witness
above M=134,753 in Round 2. The watcher verified every newly appearing candidate with exact boxsum
(`outputs/watch_new_candidates.jsonl`, 5 unique sets, 0 conflicts, max M 134,753) and was stopped at
wrap-up; `outputs/ALERT_candidates_above_134753.json` was never created.
**Unmaterialized arithmetic ceiling (corrected wording, per qd-pod3):** w02's `r2_s01_stdout.txt` /
`r2_s01_alt_gadgets.json` reports an **arithmetic ceiling** d10 M=367²+10²=**134,789**, assuming
s=367 auxiliary X for a t=10 orientation (alternate 367-code hash 09358577, max_valid_t=10).
This is **NOT a materialized candidate witness**: w02's own `r2_s02` shows best auxiliary overlap
6 → s=361 → a12=**134,669**; `r2_s03`/`r2_s04` bigint ILS reached s=363 → a12=**134,709**
(<134,753). So the **best actual a12 for t=10 is 134,709**; 134,789 is only an unmaterialized
arithmetic ceiling, not a witness, not a new record, and NOT in the verified ledger. (Arithmetic
cross-check of the lead's numbers: a12=367²+20·(s−362) gives 134,669 at s=361, 134,709 at s=363,
134,789 at s=367.) If w02 later materializes a full explicit discrete_z7 witness, verify it then.

## 4. Audit support (`ROUND2_audit_support.json`)

`scripts/audit_support.py` inventories the round-2 pod dirs: per-agent file counts, presence of
`submission.json`/`README.md`, submission `status`, numeric M values ≥134,753, any paths containing
INVALID/rejected/retract/quarantine, witness files with M>134,753, plus the ledger flags and the
embedded coset-claim verdict. Final captured snapshot: only qd-pod3 and qd-p3-w23 had submission/README on disk at the moment of
the scan (workers still finalizing); no invalid/retracted paths, no claimed M>134,753 in submissions,
no witness files >134,753, and the embedded coset-claim verdict is true. Rerun at sync time with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_support.py`.

## Commands (from this directory)

```bash
export CUDA_VISIBLE_DEVICES=""
PY=/opt/homebrew/opt/python@3.15/bin/python3
# checker selftest (same checker as Round 1)
$PY -B -W error scripts/z7_exact.py selftest --json-out outputs/selftest_round2.json
# round1 reference re-verification (my checker; pinned run from campaign root)
$PY -B -W error scripts/z7_exact.py verify <witness> --methods bitset_np,boxsum --json-out outputs/...
# coset-structure claim
$PY -B -W error scripts/coset_claim_verify.py <witness.json> --json-out-dir outputs
$PY -B -W error scripts/summarize_coset.py
# round2 ledger (incremental; pinned for candidates M>134753 takes minutes each)
$PY -B -W error scripts/round2_ledger.py --pinned-records
# audit support
$PY -B -W error scripts/audit_support.py
# background watcher (new candidates; exact boxsum)
$PY -B -W error scripts/watch_round2.py --max-seconds 3600 --interval 15
```

## Honest status / limits

- **No baseline-beating witness** at the verified snapshot; no valid candidate above M=134,753 observed
  in the captured ledger/watch logs (if one appears, `candidates_exceeding_134753` and
  `ALERT_candidates_above_134753.json` record it and it is reported to `qd-pod3` + `lead`).
- Pinned v1.1.0 is run on the three round-1 reference witnesses (accepted) and on round-2 candidates
  with M>134,753; below-record new candidates are covered by my exact boxsum certificate and marked
  `pinned_deferred` (not claimed as pinned-passed).
- The coset verification confirms the descriptive structure claim; it does **not** claim any refill
  gain — the 32 size-367 cosets have all 16,807 inner words blocked by their own full fiber
  (`addable=0`), consistent with maximality.
- All arithmetic acceptance decisions are pure integer/exact Boolean; no floats used.
- Round-1 files were read only; all writes are inside this agent directory; no `__pycache__`/binaries
  (Python `-B`).
