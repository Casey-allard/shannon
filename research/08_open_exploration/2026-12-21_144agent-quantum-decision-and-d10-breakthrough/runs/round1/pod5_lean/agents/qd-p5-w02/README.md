# qd-p5-w02 — full kernel certificate for the d5 M=367 cyclic-L∞ packing

## Result

`qd-p5-w02.lean` is a standalone Lean 4.32.2 module (`import Init`, `import Init.Omega`, no Mathlib/Std,
no `#eval`, no `native_decide`, no `sorry`/`admit`/custom axiom) that kernel-certifies:

```lean
theorem qd5_seed367_packing : Packing d5_M367
theorem qd5_seed367_p5Z7Packing : p5Z7Packing 5 d5_M367
theorem qd5_seed367_M : ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 367
theorem qd5_seed367_length : d5_M367.length = 367
```

Here `Z7Point 5 := Fin 5 → Fin 7`, `p5Z7Conflict d x y := ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2`
(the canonical cyclic-L∞ conflict used by the prior Pod-5 master), `p5Z7Packing d S := S.Nodup ∧
∀ x∈S, ∀ y∈S, x≠y → ¬ p5Z7Conflict d x y`, and `Packing S` is the same predicate.
Thus the 367-point integer seed is certified as a cyclic-L∞ packing, fully in the Lean kernel.

This is an **intermediate seed certificate** (M=367 at d=5), not a new world record / baseline beat.
No search or polishing was performed. The only claims are the concrete packing above and the generic
soundness chain.

## Seed embedding

The 367 points are embedded compactly as 5-digit base-7 tuples (`Pt = Fin 7 × Fin 7 × Fin 7 × Fin 7 × Fin 7`)
grouped into 49 prefix buckets keyed by the first two coordinates (`Key = Fin 7 × Fin 7`).
`audit_seed.py` (pinned Python, standard library only) parses the embedded buckets back out of
`qd-p5-w02.lean`, checks that they flatten to exactly `seeds/d5_M367.txt` in order and as a multiset,
checks the seed SHA-256 `d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`, and independently
reports zero conflicting distinct pairs. Output is in `audit_seed.log` (`status: PASS`).

## Spatial-bucket checker and soundness chain

Definitions in `qd-p5-w02.lean`:

- `near7 a b : Bool` — Boolean one-coordinate conflict test on `Fin 7`; proved equivalent to
  `p5Cyc 7 a.val b.val < 2` (`near7_iff`), symmetric (`near7_symm`), reflexive (`near7_self`).
- `keyOf p` — prefix key `(p.c0, p.c1)`; `prefCompat k1 k2` tests the two key coordinates with `near7`;
  `suffixConflict x y` tests the remaining three coordinates.
- `rawConflict x y := prefCompat (keyOf x) (keyOf y) && suffixConflict x y`
  (proved equivalent to `p5Z7Conflict 5 (ptToZ7 x) (ptToZ7 y)` by `rawConflict_iff_p5`).
- `bucketOk b` — certifies every point of bucket `b` has prefix key equal to the bucket key `b.1`
  (so the partition is checked, not trusted).
- `noConfList l` — checks suffix non-conflict for all unordered pairs within a list; it also forces
  `l.Nodup` (a duplicate is a self-conflict in the suffix), proved by `noConfList_spec`.
- `crossCheck b1 b2` — checks suffix non-conflict for all point pairs across two bucket lists
  (`crossCheck_spec`).
- `pairwiseCheck f l` — unordered pairwise `f` check over bucket entries; proved equivalent to
  `List.Pairwise` (`pairwiseCheck_iff`) and indexed properly (`pairwiseCheck_spec`).
- `bucketCheck bs` — checks (a) every bucket satisfies `bucketOk b && noConfList b.2`, and
  (b) every unordered pair of bucket entries whose keys are `prefCompat` satisfies `crossCheck`.
  Prefix-incompatible bucket pairs are skipped soundly: if two points conflict, their prefix keys are
  coordinate-wise within cyclic distance <2, hence the two buckets are either the same entry (handled
  by `noConfList`) or a compatible pair (handled by `crossCheck`).

Soundness theorem:

```lean
theorem bucketCheck_sound (bs : List (Key × List Pt)) (h : bucketCheck bs = true) :
    RawPacking (bs.map Prod.snd).flatten
```

`bucketCheck_sound` is assembled from `bucketCheck_nodup` (per-bucket `noConfList` plus
`crossCheck` between compatible buckets excludes duplicates and conflicts across buckets) and
`bucketCheck_noconflict` (the index case split using `pairwiseCheck_spec` and symmetry of
`prefCompat`/`suffixConflict`). `raw_to_packing` maps `RawPacking` on `Pt` to canonical
`Packing` on `Z7Point 5` using `rawConflict_iff_p5` and injectivity `ptToZ7_inj` (with
`nodup_map_of_inj`). The concrete Bool check is closed purely by kernel reduction:

```lean
theorem qd5_seed367_bucketCheck : bucketCheck d5_M367_buckets = true := by decide
```

No `#eval`, `native_decide`, `bv_decide`, `sorry`, `admit`, or user axiom is present
(static scan by the stricter v1.1.0 verifier passes).

## Candidate-pair measurement and kernel time

Prefix k=2 bucket statistics for the embedded seed (from `audit_seed.log`):

| quantity | value |
|---|---:|
| points M | 367 |
| buckets | 49 |
| bucket sizes | 6 (×4), 7 (×22), 8 (×18), 9 (×5) |
| within-bucket unordered candidate pairs | 1,206 |
| prefix-compatible bucket pairs | 196 |
| cross-bucket candidate pairs | 10,966 |
| **total candidate point pairs checked** | **12,172** |
| naive unordered pairs C(367,2) | 67,161 |
| candidate fraction | 18.12% |
| conflicting distinct pairs | 0 |

So 12,172 candidate pairs are checked instead of 67,161 (about 5.5× fewer pair checks).
(Kernel micro-benchmarks showed k=3/k=4 reduce suffix pair checks but add tens of thousands of
kernel `prefCompat` evaluations over bucket pairs and were much slower in this kernel; k=2 was
selected as the fastest measured option. Exact timings are in `time.log` and `submission.json`.)

Fresh compile, command exactly:

```
/opt/homebrew/bin/lean qd-p5-w02.lean
```

Result: **exit code 0**, Lean 4.32.2 (arm64-apple-darwin24.6.0). Measured with pinned Python
subprocess timing + `resource.getrusage(RUSAGE_CHILDREN)`:

- wall: **120.746 s**
- user: **19.520 s**
- sys: **3.733 s**

The wall time includes strong contention on the shared campaign host (many concurrent agents);
the user time is the kernel CPU budget for the module (including the 12,172-pair `decide` check).
`compile.log` contains the complete stdout+stderr (the 36 `#print axioms` lines only, no errors or
warnings); `axioms.log` is the identical extracted `#print axioms` log.

## Axioms

All 36 exported theorem declarations are audited in `compile.log`/`axioms.log`. The axiom union is
exactly `{propext, Quot.sound}` — a subset of the allowed `{propext, Classical.choice, Quot.sound}`
(no `Classical.choice`, no `sorryAx`, no `Lean.ofReduceBool`). Seven helper/audit lemmas are completely
axiom-free.

## Independent strict verifier

Command from this directory:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  <campaign_root>/checks/verify_lower_and_quantum.py \
  --manifest lean_manifest.json --rerun-lean --json-out verifier_result.json
```

(`../../../checks` is `campaign_root/checks`; the command used the absolute path to it.)

Result: verifier **v1.1.0**, `ok: true`, `status: verified`,
`summary: {"checked":1,"passed":1,"failed":0,"accepted_as_certificate":1}`, 164 checks all passed,
including static forbidden-token/import scan, manifest/declaration cross-checks, fresh pinned
Lean 4.32.2 `--trust=0` replay (all `#print axioms` match), and `capture.parsed_matches_replay`.
Log: `verifier.log`, machine-readable result: `verifier_result.json`.

## Files

- `qd-p5-w02.lean` — primary standalone module (23.8 KB, 532 lines; no #eval/sorry/etc.)
- `compile.log` — full compile stdout+stderr incl. all `#print axioms` lines
- `axioms.log` — extracted `#print axioms` log
- `time.log`, `exit_code.txt` — measured wall/user/sys timing and exit code
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
- `README.md`, `submission.json` — this report and structured submission
- `audit_seed.py`, `audit_seed.log` — deterministic seed-embedding / conflict audit
- `verifier.log`, `verifier_result.json` — strict verifier rerun logs (with `--rerun-lean`)
