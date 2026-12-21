# lq-p3-w22 — Round-2 fast exact d=6 discrete verifier / red-team

Agent `lq-p3-w22`, Pod 3 reallocated (`pod3_d6_support`), shared task `task-31`, timeline tree `tree-cf3b9aaf4be9b9c1`.
All writes are under `runs/round2/pod3_d6_support/agents/lq-p3-w22/` only. No subagents, no git, no installs, no GPU,
no protected/Round-1 writes. Shared verifier `checks/verify_lower_and_quantum.py` is only invoked read-only.

## Deliverables

| file | contents |
|---|---|
| `d6_verify_r2.py` | pure-stdlib deterministic fast d=6 verifier (sha256 `ff9fd01195c84b17c5d58c25e953c97aeaf7aeb2f00c3d4ac4800a47dee1597a`) |
| `selftest_output.txt` | selftest log + JSON: **28/28 PASS, 0 FAIL** |
| `base_verification.json` | common/base M1119 and M1120: exact own verification + shared verifier reports + sha256 checks |
| `verification_report.json` | runtime scan of all JSON under `runs/round2/pod3_d6_support/agents/**`, per-file hashes/mtimes, candidate verdicts |
| `candidate_verdicts.json` | compact candidate verdict ledger |
| `shared_verifier/*.json`, `shared_verifier/*.log` | captured `checks/verify_lower_and_quantum.py --witness PATH --json-out ...` reports for base (and any scanned witnesses) |

## Exact methods (d=6 fixed, Z_7^6)

`WITNESS_FORMAT.md` / `ROUND2_PROTOCOL.md`: zero-conflict means every two distinct points satisfy
`max_i cyc_dist_7(x_i,y_i) >= 2`, i.e. no pair at cyclic Chebyshev distance <= 1. Closed radius-1
boxes of valid codewords may overlap (distance exactly 2 is allowed); only codeword centers are
forbidden inside another center's box.

- **Method A (`center_bitset_closed_box_marking_7^6`)** — build ambient center bitset `S` over all
  `7^6 = 117,649` cells (`sum_i x_i 7^i`). For every center `x in S`, build the 729-centre closed
  cyclic box `x + {-1,0,1}^6` as a big-int mask and assert `(S & box(x)) == {x}`; count conflicting
  centers and explicit example pairs. Also checks `popcount(S) == M` (distinct centers). This is the
  exact `N[x]∩S={x}` / center-bitset box test, not neighborhood disjointness.
- **Method B (`literal_direct_pairwise_cyclic_chebyshev`)** — literal `O(M^2 d)` direct pairwise loop
  over all pairs with exact cyclic-Coordinate distance via a 7x7 table; exact histogram for
  distances 0,1,2,3; conflicts are pairs at distance <= 1 with example indices/points. Max cyclic
  distance on C7 is 3; min cyclic Chebyshev distance and both histograms are reported.
- Methods A and B must agree; both must be zero-conflict and points distinct for validity.
- Schema checks: `kind == "discrete_z7"`, `d == 6`, nonempty string `witness_id`, nonnegative integer
  `claimed_M`, `claimed_M == len(points)`, every point length 6, integer (not bool) coordinates in
  `[0,6]`; duplicates rejected.
- Baseline is exact integer arithmetic: beats iff `M * 10^(16*6) > 32588407547461085^6`.
  Computed exact least integer `M` to beat the baseline is **1198** (reported and selftested;
  1197 not beating, 1198 beating). Float/Decimal root values are display-only.
- Shared verifier: every base witness and every scanned `discrete_z7` witness is also run through
  `checks/verify_lower_and_quantum.py --witness PATH --json-out ...` from the campaign root with the
  pinned Python and `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`; its return code,
  `accepted`, failed checks, stdout/stderr log and JSON report are captured.

## Selftests (`selftest_output.txt`): 28/28 PASS

Valid fixtures: common/base `witness_d6_M1120.json` (M=1120), `witness_d6_M1119.json` (M=1119),
seed `d6_M1118.txt` (M=1118); tiny valid boundary distance exactly 2 in one coordinate; distance
5 mod 7 (cyclic distance 2) non-conflict; mixed 4-point set. Invalid fixtures: duplicate point;
near-conflict at difference 6 mod 7 in **one** coordinate only (reported exactly 1 pair at distance
1); conflicts diagonal/all-dims and one coordinate; coordinate 7 and 8 out of range; negative
coordinate; `claimed_M` mismatch (too high and zero); non-integer coordinates (float/string/bool);
wrong point lengths 5 and 7; wrong `d` 5 and 7; wrong kind; points not list; missing witness_id;
boolean claimed_M. Baseline threshold unit test confirms exact threshold 1198.

Command:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_verify_r2.py --selftest
```

## Common/base verification (`base_verification.json`)

Both base witnesses pass own Method A and Method B, have the exact expected SHA-256, and are
`accepted: true` by the shared verifier (0 failed checks, agreement own-vs-shared true):

| witness | d | M | sha256 | expected sha match | min cyclic dist | pairs at distance 1 | pairs at dist 2 | pairs at dist 3 | own valid | shared accepted | beats baseline |
|---|---:|---:|---|---|---:|---:|---:|---:|---|---|---|
| `witness_d6_M1119.json` | 6 | 1119 | `53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e` | yes | 2 | 0 | 84901 | 540620 | true | true | false |
| `witness_d6_M1120.json` | 6 | 1120 | `ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7` | yes | 2 | 0 | 84994 | 541646 | true | true | false |

M=1120 is confirmed as the current verified intermediate d6 record; M=1198 is the least integer
that beats the certified baseline (`3.2588407547461085`), so M=1119/M=1120 are **not** baseline
improvements. Wall-clock timings on the contended host are recorded in the JSON (method A ~17-19 s,
method B ~1.0-1.2 s per ~1120-point witness; shared verifier 0.95-1.47 s).

## Runtime scan (`verification_report.json`, `candidate_verdicts.json`)

The scan walks every `*.json` under `runs/round2/pod3_d6_support/agents/**` sorted by path, recording
relative path, size, mtime UTC/ns, sha256, parse errors, classification, full own verification,
shared-verifier invocation result, agreement, and a candidate verdict. Final snapshot generated
`2026-12-21T03:46:18Z`: **39 JSON files total, 1 `discrete_z7` witness found, 38 non-witness JSON,
0 parse errors, 0 baseline-beating witnesses**. The one witness is
`lq-p3-w07/best_d6_M1120_base.json` (witness_id `lq-p3-w07-d6-M1120-lns-setA-base-v1`,
sha256 `12771f82cebb2a544855e753bbcad98cd33c9d2bc59f3924425897f0da1548c9`), M=1120, valid by both
own methods and shared verifier accepted (0 failed checks, agreement true), verdict
`valid_matches_common_base_M1120_not_new`. Therefore the scan snapshot adds **no new d6 candidates**;
all verified d6 evidence remains common/base M1119/M1120 (and seed M1118). Candidate verdicts:
- any valid `M > 1120` → `new_intermediate_record_above_M1120` (if `M >= 1198` additionally
  `baseline_beating_candidate_requires_sync_confirmation`);
- valid `M == 1120` → `valid_matches_common_base_M1120_not_new`;
- valid `M == 1119` → `valid_matches_common_base_M1119_not_new`;
- invalid → `rejected_invalid` (own and shared verdicts compared; disagreements flagged).

Other workers were still writing at wrap-up; **rerun the scan on the frozen tree**:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d6_verify_r2.py --scan
```

The scan is deterministic and does not modify other workers' files; it only reads their JSON and
writes reports/shared logs under this agent directory. Mtimes and sha256 are recorded so the lead
can confirm the snapshot. Any new valid M>1120 witness will be reported with both exact methods,
shared verifier acceptance, source sha256, and verdict for `ROUND2_REPORT.md/json`.

## Honest limitations

- This is an exact finite-d witness verifier, not a global optimality proof; no claim about maximum
  d6 code size or `alpha(C7^6)` beyond explicit verified witnesses.
- Method A is the per-centre closed-box marking over `7^6` cells; Method B is literal direct pairwise
  cyclic Chebyshev (independent code path). Both are exact integer computations; no floats/numpy
  are used in certification.
- If the shared verifier rejects a witness our own methods accept (or vice versa), the report records
  `disagreement` and both error/check lists; no silent override.
- No baseline-beating witness was found; certified lower bound is unchanged.
