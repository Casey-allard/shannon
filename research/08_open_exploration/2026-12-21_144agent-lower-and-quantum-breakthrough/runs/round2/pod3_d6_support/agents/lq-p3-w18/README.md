# lq-p3-w18 — Round-2 canonical d=6 witness registry / hasher / exact verifier / merger

**Agent:** lq-p3-w18 (Pod 3, reallocated d=6 discrete support)
**Campaign:** `2026-12-21_144agent-lower-and-quantum-breakthrough`
**Timeline:** tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3,lq-reallocate`; shared task `task-31`
**Write scope:** only
`runs/round2/pod3_d6_support/agents/lq-p3-w18/`
**Status:** `computer-assisted (exact arithmetic)` — tooling delivered; all d=6 witnesses
present at final scan time verified exact; no new `M > 1120` candidate present at scan
time; no baseline beat (`M >= 1198` threshold).

## 0. Result at final runtime snapshot (2026-12-21T04:12:18Z)

`scripts/d6gw.py all` scanned **87 JSON files** under the Pod-3 Round-2 tree
(`common/base`, `agents/`, `agents/lq-p3-w18/merged_candidates`; own agent dir
skipped during the agents scan, then its `merged_candidates/` included explicitly):
**3 `discrete_z7` d=6 witness files** (84 non-witness JSONs ignored, 0 parse errors,
0 root errors). All 3 passed exact verification with zero conflicts:

| role | witness_id | M | file bytes | file sha256 | canonical stream sha256 | canonical sorted-set sha256 |
|---|---|---:|---:|---|---|---|
| pod3 round2 agent candidate | `lq-p3-w07-d6-M1120-lns-setA-base-v1` | 1,120 | 16,023 | `12771f82cebb2a544855e753bbcad98cd33c9d2bc59f3924425897f0da1548c9` | `2d96358c610117ffc18e68d2165ad3b21c0c50797d9c788b984a421de713b025` | `2d96358c610117ffc18e68d2165ad3b21c0c50797d9c788b984a421de713b025` |
| round2 base reference | `lq-p1-w09-d6-M1120-lns-v1` | 1,120 | 50,463 | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | `1056e3118763acd971c290a5fec1e216a58ec022ed719402e37a70cd7b164f7a` | `2d96358c610117ffc18e68d2165ad3b21c0c50797d9c788b984a421de713b025` |
| round2 base reference | `lq-p1-w09-d6-M1119-lns-v1` | 1,119 | 50,402 | `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e` | `25ba49d3cd35e88776163efef82d7beab61e325e1288263ed4422a686f41c250` | `379e811ca41031c6e45554d7aa15ac5d17d23d75c91d68218ee35d249d318e66` |

**Dedup finding:** `lq-p3-w07/best_d6_M1120_base.json` is the **same point set** as
`common/base/witness_d6_M1120.json` (sorted-set sha
`2d96358c…3025`; intersection 1120, union 1120; file bytes and stream hash differ only
because the file formatting/extra fields/point order differ). Unique point sets = 2
(M=1120 and M=1119).

**Merge finding:** the only distinct union is `M1119 ∪ M1120` = 1532 candidates, which
is **not independent**; exact center-bitset check returns explicit conflict pair
`[0,0,0,1,4,5]` vs `[1,0,0,1,4,5]` (cyclic distance 1 in coordinate 0, equal in all
others). No valid union / merged witness exists; `merged_candidates/` is empty. Greedy
union likewise stops at M=1120.

**Best verified d=6 candidate at scan time: M=1120** — the existing Round-1/2
intermediate record (base reference and the w07 identical-set copy). There is **no new
`M > 1120` candidate** in the scanned Pod-3 Round-2 agents at scan time;
`is_new_intermediate_record_over_1120 = false`; `beats_certified_baseline = false`
(threshold `M >= 1198`; exact shortfall 78 points). No global optimality claim; this is
a runtime snapshot — rerun the CLI to refresh if agents write later.

## 1. Deliverables

| path | what |
|---|---|
| `scripts/d6gw.py` | main library + CLI: canonical streaming hashes, exact verification methods A/B/C, dedup, merge/union, registry, shared-verifier runner, reports |
| `scripts/run_shared_verifier.py` | batch wrapper: runs `checks/verify_lower_and_quantum.py --witness PATH` once per witness, merged JSON report |
| `scripts/selftest_d6gw.py` | 26 deterministic positive/negative self-tests (temp fixtures only in `/tmp`) |
| `scripts/make_manifest.py` | writes `manifest.json` (sizes + sha256 of every file except itself) |
| `registry.json` | canonical d=6 witness registry at final scan time |
| `verification_report.json` | per-record exact method outputs (A/B/C), hashes, baseline, overlap, shared-verifier summary, merge report |
| `shared_verifier_report.json` | per-witness campaign shared-verifier results (3/3 accepted, status `verified`) |
| `best_candidate_report.json` | **the requested best-candidate report**: scan snapshot, best verified candidate, candidates, dedup, merge, policy, conclusion |
| `selftest_output.json` | 26/26 tests pass |
| `all_run.log` | captured stdout of the final `scripts/d6gw.py all` run |
| `manifest.json` | sizes/hashes of all files + structured witness summary |

## 2. Canonical hashes (streaming)

Implemented in `d6gw.canonical_hashes` point-by-point (no giant concatenated byte
buffer; d=6, coordinates 0..6):

- `canonical_stream_sha256`: SHA-256 of raw point bytes in **file order**, one raw byte
  per coordinate (6 bytes/point). Order-sensitive; matches the Round-1 `genlib` raw-byte
  stream encoding convention.
- `canonical_sorted_set_sha256`: SHA-256 of raw point bytes of the lexicographically
  **sorted unique point set** — order-invariant dedup/registry key.
- `file_sha256`: SHA-256 of the witness JSON file bytes.
- also records `M`, `distinct_points`, `stream_bytes`, `sorted_set_bytes`.

Example (base M1120): file `ed86c4fe…a0d7`; file-order stream
`1056e311…4f7a`; sorted-set `2d96358c…3025`. The w07 copy is the same point set with
sorted file order, so its stream hash equals its sorted-set hash.

## 3. Exact verification methods

Every d=6 candidate with parseable points is checked by **three** exact methods; all
must agree (`methods_agree`). Full outputs are in `verification_report.json`:

- **Method A — center bitset / box method `N[x] ∩ S = {x}`** (as required by
  `ROUND2_PROTOCOL.md`): universe `Z_7^6` = 117,649 vertices in a big-int bitset `S` of
  centers (raw `bytearray` → int). Coordinate-value masks `M[i][v]` are precomputed for
  all 117,649 positions; for each center `x`, its closed cyclic box `N[x]` is the
  intersection over `i=0..5` of `M[i][(x_i-1)%7] | M[i][x_i] | M[i][(x_i+1)%7]`
  (box size `3^6=729`). Require `N[x] & S == {x}`; a hit with another center reports
  its exact bit decoding and pair points. Duplicates are also detected and reported.
- **Method B — direct cyclic pairwise** (pure Python, exact integer arithmetic): every
  pair, conflict iff all six coordinates have cyclic distance
  `min(|dx|, 7-|dx|) <= 1`. All pairs checked: 626,640 for M=1120, 625,521 for M=1119.
- **Method C — index bitsets** (independent big-int cross-check): coordinate-value
  bitsets over the `M` point indices; candidate neighbors = intersection over coords of
  unions over `{v-1,v,v+1}`; require singleton self.

At final scan: all 3 records `exact_independent=true`, `methods_agree=true`, zero
conflicts in A/B/C. `schema_errors=[]`, `record_valid_format=true`.

**Shared campaign verifier:** `scripts/d6gw.py` ran
`checks/verify_lower_and_quantum.py --witness PATH --json-out TEMP` as a separate
subprocess per witness (so duplicate `witness_id`s across directories cannot poison the
verifier's global-uniqueness check). Result in `shared_verifier_report.json`: **3
checked / 3 accepted / 0 rejected**, each `ok=true, accepted=true, status="verified"`,
`beats_certified_baseline=false`. The base M1120 reference was also independently
re-verified by the shared verifier.

## 4. Dedup / merge semantics

- Dedup groups registry records by `canonical_sorted_set_sha256`; duplicate groups are
  reported with all paths/witness_ids (one group here: the two M=1120 files above).
- Overlap against base `witness_d6_M1120.json` is reported per record:
  intersection, union, containment flags, Jaccard numerator/denominator. M1119 vs M1120:
  intersection 707, union 1532.
- Merge: all unordered pairs of **unique valid independent point sets** are unioned and
  checked exactly with the center-bitset/box method; if the union is valid and new, it
  is confirmed by direct cyclic pairwise, written as an explicit WITNESS_FORMAT-ish
  JSON (with merged `source` provenance) under `merged_candidates/`, fully re-verified
  (A/B/C + shared verifier) and added to the registry/report. A greedy union chain is
  also run. Invalid unions record the explicit exact conflict pair (falsifier).
- Final result: `pairs_checked=1`, `valid_unions_total=0`, `valid_unions_new_sets=0`,
  `new_merged_witnesses=[]`, invalid pair as quoted in §0.
- Any future valid merge `M > 1120` would automatically be written, verified shared,
  and become `best_candidate_report.json.best_verified_overall_including_merges`.

## 5. d=6 materialization / compact-generator policy

`d6gw.d6_policy()` (also `d6gw.py policy`): any d=6 independent set satisfies
`M <= 7^6 = 117,649 = 117,649 < 200,000` materialization cap. Therefore **every d=6
witness is always materialized as explicit `WITNESS_FORMAT` JSON; the `>200k`
compact-generator branch is never relevant for d=6**, and the merger always writes
explicit points lists (asserted `M <= min(7^6, 200000)` in `write_merged_witness`).
No compact generator files are produced in Round 2 for d=6.

## 6. CLI for the lead (validate every Round-2 candidate)

Run from this agent directory with the pinned interpreter:
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

```bash
# Full pipeline: scan pod3 round2 agents + base + merged, hash, 3 exact methods,
# per-witness shared verifier, dedup, pairwise+greedy merge, write all 4 JSON reports.
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/d6gw.py all
# One-command validation of any candidate directory elsewhere (e.g. Pod1/Round-2):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/d6gw.py all --extra-dir ../../pod1_d6_push
# Discovery + hashes only (no heavy verification):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/d6gw.py scan --include-pod1
# Verify specific witness files (exact A/B/C + shared verifier; exit 0 iff all pass):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/d6gw.py verify PATH [PATH ...] [--no-shared] [--json-out FILE]
# Hashes only:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/d6gw.py hash PATH [PATH ...]
# Policy:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/d6gw.py policy
# Shared verifier wrapper alone:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/run_shared_verifier.py PATH [PATH ...] --json-out FILE
```

`all` options: `--extra-dir DIR` (repeatable additional scan root), `--include-pod1`
(adds `runs/round2/pod1_d6_push`), `--no-shared`, `--quiet`. `verify` accepts any
`discrete_z7` JSON; for non-d6 it reports `eligible_d6=false`; for invalid candidates it
reports schema errors and any exact conflict pair points. `all` never modifies scanned
dirs; it only writes inside this agent directory (reports + `merged_candidates/`).

## 7. Self-tests and limitations

- `selftest_d6gw.py`: **26/26 pass**: exact small 2^6 valid set passes A/B/C; injected
  adjacent conflict found by all three with correct pair (including cyclic wrap 6↔0);
  duplicate detected; hash order-sensitivity of stream vs invariance of sorted-set hash,
  manual SHA check; witness loader valid/bad `claimed_M`, bad kind, bad coord, bad
  length; d6 policy (`7^6=117649<=200000`, compact generator not required); exact
  baseline boundary `1197` false / `1198` true, intermediate flag at 1121, exact margin
  sign; overlap computation.
- **Limitations / honesty:** results are a snapshot at the timestamp in
  `best_candidate_report.json`; Round-2 agents may still emit files after the scan.
  Rerun `d6gw.py all` to refresh. No optimality claim for d=6, only exact verification of
  the explicit witnesses present. Merge search is pairwise + greedy over registered
  unique sets, not a proof that no other union/exchange exists. Shared verifier runs
  one process per witness; very large numbers of candidates will take longer.
- Environment: pinned Python 3.15, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`; temp summary
  files only in `/tmp` and removed; no installs/OR-Tools/GPU/git; no `__pycache__`.
