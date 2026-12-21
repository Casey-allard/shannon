# qd-p5-w04 — kernel-checked d=6, M=1120 cyclic-L∞ packing

## Result

**COMPLETE for the assigned target.** `qd-p5-w04.lean` contains a standalone,
`Init`-only (+ `Init.Omega`) Lean 4.32.2 proof that the 1120 points of
`seeds/d6_M1120.json` form a cyclic-L∞ packing in `Z_7^6`:

```lean
theorem Pod5.p5SeedD6_packing :
    ∃ S : List (Z7Point 6), p5Z7Packing 6 S ∧ S.length = 1120
```

The proof is a kernel `decide` (`by decide`, **not** native evaluation) of an
O(M) spatial-bucket checker over an explicit depth-5 trie of coordinate
buckets. The seed is an **intermediate record** (the baseline-beating d6
threshold is M=1198); this result makes no asymptotic or corridor move.

Evidence files in this directory:

| file | content |
|---|---|
| `qd-p5-w04.lean` | final standalone Lean module (1,343 lines) |
| `compile.log` / `axioms.log` | captured `#print axioms` output (identical) |
| `exit_code.txt` | `0` |
| `compile.time` | `real 109.75 / user 17.97 / sys 2.50` seconds |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest (30 declarations) |
| `verifier_result.json` / `verifier_stdout.txt` | shared verifier v1.1.0 report |
| `stats.json` | machine-readable exact counts/timings below |
| `build_lean.py`, `proof_template.lean.in` | deterministic generator of the Lean module from the seed |
| `explore.py`, `explore_subsets.py`, `count_stats.py` | independent Python exploration/count scripts |
| `make_manifest.py` | builds the manifest from the compile log |

Seed: `seeds/d6_M1120.json`, sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`,
1120 distinct points in `{0..6}^6`.

## Exact candidate-pair counts

Independent Python check of the seed: 1120 distinct points, 626,640 unordered
pairs, 0 conflicting pairs (`count_stats.py`).

### Flat prefix buckets, original coordinate prefix `(0,..,k-1)`

| k | nonempty buckets | max bucket | same-bucket pairs | close bucket pairs | cross-bucket point pairs | candidate pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 213 | 96,044 | 7 | 168,244 | 264,288 |
| 2 | 49 | 39 | 13,570 | 196 | 99,016 | 112,586 |
| 3 | 334 | 8 | 1,676 | 4,232 | 45,996 | 47,672 |
| 4 | 958 | 2 | 162 | 14,384 | 19,214 | 19,376 |
| 5 | 1,116 | 2 | 4 | 6,138 | 6,165 | 6,169 |

The k=3 row reproduces the prior-plan measurement (334 buckets / 47,672
candidate pairs). Exploring the C(6,k) coordinate subsets found substantially
better partitions:

| k | best subset | buckets | close bucket pairs | same-bucket pairs | cross-bucket point pairs | candidate pairs |
|---:|---|---:|---:|---:|---:|---:|
| 3 | (0,1,4) | 266 | 2,629 | 2,421 | 43,428 | 45,849 |
| 4 | (1,2,3,5) | 412 | 2,193 | 1,090 | 15,665 | 16,755 |
| 5 | (1,2,3,4,5) | 772 | 1,569 | 348 | 2,875 | **3,223** |

### Chosen design: k=5 trie, prefix order `(5,4,3,2,1)`, suffix coordinate `0`

- 772 nonempty prefix buckets: 424 singleton leaves and 348 two-point leaves.
- 1,569 close pairs of buckets.
- Candidate point pairs: **3,223** = 348 same-bucket + 2,875 close-cross-bucket
  (a **194.4×** reduction from the 626,640 naive pairs).
- Internal trie nodes by depth: `{0:1, 1:7, 2:49, 3:342, 4:733}`.
- Exact simulated checker workload: **43,416** primitive `close` evaluations:
  - 348 in `okPairs` (within leaves),
  - 2,875 in `okCrossLeaf` (cross leaf pairs),
  - 1,764 sibling child-pair tests in `crossOne/crossTwo` inside `withinChildren`,
  - 38,429 child-pair tests between node pairs in `checkCross`.
  The naive checker would evaluate up to `6 * 626,640 = 3,759,840` coordinate
  `close` calls.

## Checker and proof structure

1. **Fast integer test.** `close a b : Bool` tests cyclic distance < 2 on
   values in `0..6` using only Nat equality/additions; `CClose` is the
   symmetric absolute-difference proposition. `close_iff_CClose` proves
   equivalence for bounded values via 49-case `decide`; `CClose_iff_cyc`
   identifies `CClose` with `p5Cyc 7 ... < 2`.
2. **Semantic vectors.** `CV n` is an indexed vector of Nat coordinates (head
   = highest coordinate). `CV.close` is componentwise cyclic-close;
   `cvToPoint` maps bounded vectors to `Z7Point n`; `cvClose_iff_point` and
   `cvEq_of_toPoint_eq` connect semantics and injectivity.
3. **Depth-indexed bucket tree.** `T0 = List Nat`,
   `T1 = List (Nat × T0)`, ..., `T5 = List (Nat × T4)`. `pts0` maps leaf
   suffix values to `CV 1`, and `lift` prepends each node key to semantic
   vectors. The trie literal `buckets : T5` has root key = coordinate 5, then
   coordinates 4,3,2,1, with leaves holding coordinate 0 values. A Python
   check verifies the flattened trie is exactly the 1120 seed points.
4. **Bucket checkers.** For each depth k=1..5, `crossOne{k}`, `crossTwo{k}`,
   `withinChildren{k}`, `checkW{k}`, `checkC{k}` only recurse into child pairs
   whose keys are cyclic-close. Leaf checks are `okPairs` (within bucket) and
   `okCrossLeaf` (between buckets). `checkW0_sound` and `checkC0_sound` prove
   the leaf specifications.
5. **Generic soundness.** By induction on the depth-indexed lists:
   - `crossOne{k}_sound` and `crossTwo{k}_sound` prove all cross-bucket point
     pairs under close prefixes are non-conflicting;
   - `withinChildren{k}_sound`, `checkW{k}_sound`, `checkC{k}_sound` use
     `pack_append`, `pack_map_cons` and the leaf/cross specifications to prove
     `PackCV (pts{k} xs)` / pointwise cross non-conflict.
   `PackCV` includes `Nodup` and pairwise non-conflict; duplicates are caught
   because `CV.close x x` is always true.
6. **Concrete kernel check.**
   - `seedWFb : WFb5 buckets = true := by decide` (bounds + sibling-key
     distinctness),
   - `seedWF : WF5 buckets := WFb5_sound seedWFb`,
   - `seedCheck : checkW5 buckets = true := by decide` (all buckets),
   - `seedCV_pack : PackCV (pts5 buckets) := checkW5_sound seedWF seedCheck`,
   - `seedPoints_packing : p5Z7Packing 6 seedPoints`,
   - `seedPoints_length : seedPoints.length = 1120`,
   - `p5SeedD6_packing : ∃ S, p5Z7Packing 6 S ∧ S.length = 1120`.

No `native_decide`, `#eval`, `sorry`, `admit`, custom axioms, unsafe/partial
declarations, or non-`Init` imports are used. Axiom union:
`{propext, Classical.choice, Quot.sound}` (each exported declaration's exact
axioms are in `lean_manifest.json`; all are a subset of the allowed set).

## Reproduce

From the campaign root:

```sh
cd runs/round1/pod5_lean/agents/qd-p5-w04
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_lean.py final
( /usr/bin/time -p /opt/homebrew/bin/lean qd-p5-w04.lean > compile.log 2> compile.time; echo $? > exit_code.txt )
cp compile.log axioms.log
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest.py
cd ../../../../..
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w04/lean_manifest.json \
  --rerun-lean --json-out runs/round1/pod5_lean/agents/qd-p5-w04/verifier_result.json
```

## Timing and verification receipts

- `/opt/homebrew/bin/lean qd-p5-w04.lean`: exit code 0; Lean 4.32.2;
  `real 109.75s / user 17.97s / sys 2.50s` on a heavily loaded host (load
  average ~331 during the timed run); the deterministic CPU work is ~18s user.
- Shared verifier `checks/verify_lower_and_quantum.py` v1.1.0:
  `status: verified`, `ok: true`, `checked: 1`, `passed: 1`, `failed: 0`,
  `accepted_as_certificate: 1`; static forbidden-token hits: 0; Lean replay
  with `--rerun-lean` passed.

## Honest scope

- Proved: the explicit 1120-point set of `seeds/d6_M1120.json` is a
  cyclic-L∞ packing in `Z_7^6` (kernel-checked, full set, not a subset).
- This is an intermediate record strictly below the certified baseline
  threshold for d=6 (M=1120 < 1198). It does **not** move the certified
  corridor `[3.2588407547461085, 3.3176672073940954]` and is not a new
  asymptotic lower bound.
- The seed data is encoded as the literal trie `buckets` in the Lean file;
  `count_stats.py` independently verifies that its flattened point multiset
  equals the JSON seed exactly and that the seed itself has 0 conflicts.
