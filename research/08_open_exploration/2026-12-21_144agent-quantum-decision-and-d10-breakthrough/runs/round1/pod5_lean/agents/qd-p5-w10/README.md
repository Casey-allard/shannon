# qd-p5-w10 — Lean certificate compiler + full d=8 M=12143 kernel packing certificate

Agent: `qd-p5-w10` (Pod 5, Round 1, campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`).
Writes are confined to `runs/round1/pod5_lean/agents/qd-p5-w10/`.

## Result (headline)

**Full kernel certificate for the d=8 seed `seeds/d8_M12143.txt` (M = 12143) is
COMPLETE.** The primary module `qd-p5-w10.lean` is standalone (`import Init`,
`import Init.Omega`), compiles under Lean 4.32.2 with exit code 0, and proves:

```lean
theorem Pod5.fullD8T_check : qdCheckTree 8 8 fullD8TRoot = true := by decide
theorem Pod5.fullD8T_length : (qdLocalRows 8 fullD8TRoot).length = 12143 := by decide
theorem Pod5.fullD8T_packing :
    ∃ S : List (Z7Point 8), p5Z7Packing 8 S ∧ S.length = 12143
```

`p5Z7Packing 8 S` is the canonical Pod-5 predicate `S.Nodup ∧ ∀ x∈S, ∀ y∈S,
x≠y → ¬ p5Z7Conflict 8 x y` with the cyclic L∞ conflict `p5Cyc 7 (x i) (y i) < 2`.
The seed sha256 used is
`79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`
(byte-identical copy `d8_M12143.seed.txt`; 12143 unique points in `Z_7^8`).

Axiom union over all 27 printed declarations is
`{propext, Classical.choice, Quot.sound}` (subset of the allowed set).
`Pod5.fullD8T_check` and `Pod5.fullD8T_length` depend on **no axioms**;
`Pod5.fullD8T_packing` depends on `[propext, Classical.choice, Quot.sound]`.
No `#eval`, no `native_decide`, no `sorry`/`admit`/`axiom`, no other imports.

Compile (from this directory):

```
/opt/homebrew/bin/lean qd-p5-w10.lean > compile.log 2>&1
echo $? > exit_code.txt
```

Measured: `exit_code = 0`, `wall_seconds = 664.50` (`compile.time`) on a heavily
loaded shared machine (other campaign agents were compiling Lean concurrently);
the log contains only the 27 `#print axioms` lines and zero errors/warnings.
This is an intermediate record strictly below the d=8 baseline-beating
threshold 12721; no corridor move is claimed.

Strict shared verifier (v1.1.0, `checks/verify_lower_and_quantum.py`):

```
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w10/lean_manifest.json \
  --json-out runs/round1/pod5_lean/agents/qd-p5-w10/verifier_result.json
```

Result: `ok = true`, `accepted_as_certificate = 1`, `passed = 1`, `failed = 0`,
**121 checks all ok** (`verifier_result.json`, `verifier_stdout.txt`). This run
validates hashes, static forbidden-token/import scans, source provenance,
compile-log exit/version and parsed `#print axioms` against the manifest. The
verifier was run **without** `--rerun-lean`; a fresh kernel replay can be run
with that flag (expected cost is the wall time above).

## Deliverables

Primary (top level of this directory):

| File | Contents |
| :--- | :--- |
| `qd-p5-w10.lean` | standalone full d=8 M=12143 certificate + generic soundness theorems (3.5 MB) |
| `compile.log` | Lean 4.32.2 output: 27 `#print axioms` lines only |
| `axioms.log` | extracted `#print axioms` lines |
| `exit_code.txt` | `0` |
| `compile.time` | `wall_seconds 664.4999530315399` |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest (`claim_id: qd-p5-w10-d8-M12143-tree`, 27 declarations, sha256 `96e619dfadac11b6793afeefdcde391cff07bb81e307ae3ac1c10364abb92515`) |
| `verifier_result.json`, `verifier_stdout.txt` | shared v1.1.0 verifier output (accepted, 121/121 checks) |
| `submission.json` | submission metadata |
| `d8_M12143.seed.txt` | read-only byte-identical copy of the d=8 seed used |
| `tools/` | runnable certificate compiler, preludes, synthetic generator, measurement tool |
| `synthetic/` | tiny synthetic d=3 witness (24 points), flat-bucket compiler validation: Lean module, compile/exit logs, manifest, verifier output |
| `synthetic_tree/` | same synthetic witness through the recursive prefix-trie checker: Lean module, compile/exit logs, manifest, verifier output |
| `logs/` | emit/measurement/negative-test logs and subset timing evidence |
| `scratch/` | intermediate experiments (prototype proof files, subset modules, superseded k=4 full attempt) |

## Part 1 — reusable Lean certificate compiler

Tooling (all deterministic, stdlib only, pinned interpreter, no pycache):

- `tools/lean_cert_compiler.py`
  - `emit --witness W --out OUT.lean [--d D] [--prefix K] [--checker tree|bucket]
    [--name NAME] [--claim-id ID] [--stats-out S.json] [--manifest-template T.json]`
  - `finalize --lean OUT.lean --compile-log compile.log --template T.json
    --axioms-log axioms.log --manifest lean_manifest.json`
  - accepts `discrete_z7` JSON (`kind`, `points`, `d`, `claimed_M` checked) or
    the commented txt format; validates coordinate bounds, duplicates and
    exact packing independently in Python before emitting;
  - `--prefix K` is optional (flat bucket defaults to a cost-minimizing k;
    tree defaults to full depth k = d);
  - embeds the witness compactly grouped as prefix/suffix coordinate lists
    (flat buckets or a nested trie);
  - emits the generic `List Nat` row-conflict checker, the generic prefix-bucket
    or recursive prefix-trie soundness theorem, the concrete
    `<name>_check := by decide`, `<name>_length`, `<name>_packing` theorems, and
    `#print axioms` lines; `emit` also writes the strict manifest template and
    full stats JSON; `finalize` parses `compile.log`, writes `axioms.log` and
    fills the strict v1.1.0 `lean_module` manifest (fail-closed: missing
    declarations or disallowed axioms raise).
- `tools/lean_prelude.lean` — generic definitions + flat prefix-bucket checker
  and `Pod5.qdCheckBuckets_sound`.
- `tools/lean_tree_prelude.lean` — same definitions + flat checker + recursive
  prefix-trie refinement (`QdNode`, `qdTreeSelf`, `qdTreePair`,
  `qdTree_sound_mutual`, `qdNodeShape`, `qdLocalRows_shape`,
  `qdRows_to_packing`, `qdCheckTree_sound`). The trie refinement is what made
  the full d=8 certificate fast enough: compared to a flat k=4 bucket pass it
  needs only close-prefix sibling comparisons along each coordinate level
  instead of all `B^2` bucket pairs / 1,019,379 suffix pairs.
- `tools/make_synthetic_witness.py` — deterministic greedy 24-point d=3 packing
  plus a deliberately corrupted duplicate copy for negative testing.
- `tools/measure_prefix_buckets.py` — exact prefix-bucket candidate-pair table
  used for the timing / scope decision.

### Synthetic validation (actual Lean compile, both checkers)

Witness: `synthetic/synthetic_d3.json` (d=3, M=24, greedy lexicographic
packing; not a record). Copies of the generated module and fresh logs are in
`synthetic/` and `synthetic_tree/`.

- Flat bucket checker (`--checker bucket --prefix 2`):
  `synthetic/synthetic_d3.lean` compiled exit 0 in wall 6.157 s
  (`synthetic/compile.time`); axioms union `{propext, Classical.choice,
  Quot.sound}`; strict verifier accepted (`synthetic/verifier_result.json`,
  `accepted_as_certificate = 1`).
- Recursive prefix-trie checker (`--checker tree`, k=d=3):
  `synthetic_tree/synthetic_d3_tree.lean` compiled exit 0 in wall 4 s; axioms
  union same allowed set; strict verifier accepted
  (`synthetic_tree/verifier_result.json`).
- Negative test: the duplicate-point witness is rejected by `emit` with
  `ValueError: witness contains duplicate points`, exit 1, and no `.lean` output
  is written (`logs/synthetic_bad_duplicate_rejection.log/.exit`).

## Part 2 — d=8 M=12143 full kernel certificate: measurements and scope decision

### Exact prefix-bucket candidate counts (d=8, M=12143)

Computed by `tools/measure_prefix_buckets.py`; full JSON in
`logs/d8_prefix_bucket_measurements.json`. "close buckets" are unordered pairs
of distinct nonempty k-prefix buckets whose prefixes are cyclic-close in every
coordinate; candidate pairs = same-bucket pairs + close-cross-bucket products.

| prefix k | nonempty buckets | max bucket | within pairs | close bucket pairs | cross pairs | candidate pairs | trie key-comparison proxy |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 2178 | 10,843,471 | 7 | 20,652,914 | 31,496,385 | 7 |
| 2 | 40 | 726 | 3,064,164 | 129 | 9,008,997 | 12,073,161 | 136 |
| 3 | 67 | 367 | 2,100,295 | 93 | 288,966 | 2,389,261 | 229 |
| 4 | 401 | 55 | 295,995 | 1,720 | 723,384 | 1,019,379 | 1,949 |
| 5 | 1929 | 9 | 37,810 | 13,663 | 394,598 | 432,408 | 15,612 |
| 6 | 10840 | 3 | 1,316 | 145,387 | 178,345 | 179,661 | 160,999 |
| 7 | 12011 | 2 | 132 | 58,202 | 59,008 | 59,140 | 219,201 |
| 8 | 12143 | 1 | 0 | 0 | 0 | 0 | 219,201 |

All candidate suffixes were checked exactly in Python for k=1..5: **0
conflicts**, and full-depth candidate conflicts = 0 (verified by the compiler's
`--prefix 4` check as well as by the Lean kernel below). The seed has 12143
unique points.

### Flat-bucket timing measurements and why the trie was adopted

- Measured subset: first 300 points of the seed (independence is inherited by
  subsets), flat bucket k=4: 20,368 candidate pairs; fresh Lean compile exit 0,
  `real 123.513 s`, `user 10.775 s`, `sys 1.501 s` under heavy machine load
  (`logs/subset_timing/`). The generic prelude alone takes ~1.5 s user
  (synthetic compile), so the kernel `decide` cost was ~9.3 s user for 20,368
  candidates ≈ **0.46 ms per candidate pair**. Linear extrapolation to the full
  flat k=4 candidate set (1,019,379 pairs, 4 suffix digits each) is ~470 s CPU.
- A full flat k=4 module (`scratch/full_k4/d8_full_k4.lean`, sha256
  `01ed8e4b…`) was launched in the background at 09:48; after 44 min wall it
  had accumulated 7:45 CPU without completing under concurrent campaign load
  and was stopped once the trie certificate finished
  (`logs/d8_full_k4_superseded_status.txt`). No flat-k4 claim is made.
- The recursive prefix trie checker (`--checker tree`, full depth k=d=8) prunes
  by every coordinate and only compares sibling/close-prefix children. It was
  generated from the same witness and compiled **exit 0 in 664.5 s wall** with
  zero errors/warnings (`compile.log`), delivering the full theorem above.
  All intermediate k=4..7 candidate counts and tree comparison proxies are in
  the table; no subsets or additional unproved axioms are used in the primary
  module.

## Theorem and axiom summary (primary)

Generic kernel-checked soundness chain (all in `qd-p5-w10.lean`):
`qdCloseNat_iff_fin`, `qdCloseDigit_iff`, `qdConfList_append`,
`qdConfList_iff`, `qdConfList_iff_z7`, `qdRowToZ7_inj`,
`qdCheckRows_sound`, flat `qdCheckBuckets_sound` + `qdShapeOk_spec`,
`qdFlatten_rows_props`, trie helpers (`qdCrossOk_symm`, `qdConfList_cons`,
`qdCheckRows_consRows`, `qdCrossOk_consRows`, `qdCrossOk_flatMapGen`,
`qdCrossOk_flatMapGen_left`, `qdTreeChildren_self`), `qdTree_sound_mutual`,
`qdNodeShape_succ`, `qdLocalRows_shape`, `qdRows_to_packing`,
`qdCheckTree_sound`; then concrete `fullD8T_check`, `fullD8T_length`,
`fullD8T_packing`.

Axioms (parsed from `compile.log`, also in `lean_manifest.json`):
- `Pod5.fullD8T_check`: `[]` (pure kernel reduction `by decide`)
- `Pod5.fullD8T_length`: `[]`
- `Pod5.fullD8T_packing`: `[Classical.choice, Quot.sound, propext]`
- union over 27 declarations: `{Classical.choice, Quot.sound, propext}`.

## Honest blockers / notes

- No blocker for the assigned deliverables: compiler built and validated on
  synthetic witnesses with real Lean compiles; full d=8 M=12143 `Packing`
  theorem proved and strict-verifier accepted.
- The seed is an intermediate d=8 record far below the 12721 baseline-beating
  threshold; this certificate does not move the certified corridor.
- Full flat-bucket k=4 kernel run was too slow under current shared load to
  finish in the observed window; the trie refinement is the delivered full
  proof. Its own compile used 664.5 s wall (under load), and `--rerun-lean`
  replay by the auditor will take comparable wall time.
- d=10 M=134705 and other records are out of this worker's assignment and were
  not attempted.
