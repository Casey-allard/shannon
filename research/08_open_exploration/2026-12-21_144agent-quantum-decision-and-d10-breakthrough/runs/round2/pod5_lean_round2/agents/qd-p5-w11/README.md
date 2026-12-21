# qd-p5-w11 — Round 2: d10 M=134753 bucket analysis and scoped Lean instantiation

**Pod 5 Round 2** · agent `qd-p5-w11` · task-45 · Priority B

## Result (honest scope)

Computed exact prefix-bucket/candidate-pair statistics for the Round-1 Pod-3
d10 record `witness_d10_M134753_canonicalPS.json` (sha256
`661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`, verified
to match). The full M=134753 witness **was not kernel-decided**: the Round-1
generic `p5CertCheck` requires candidate-pair conflict tests plus an ordered
B^2 bucket-key adjacency scan, and measured kernel cost makes the full
instance infeasible.

Delivered instead, compiled and strict-verified:

- The full Round-1 generic prefix-bucket format and soundness theorem
  (`Pod5.Bucket d k`, `Pod5.p5CertCheck`, `Pod5.p5CertCheck_sound`) in the
  standalone Round-2 primary `qd-p5-w11.lean` (generic API preserved, ready
  for any new Pod-3 record).
- A **scoped** concrete instantiation from the d10 M=134753 witness: the
  first N=32 points, grouped by k=7 prefix coordinates into B=11 buckets
  (max bucket size 8; same-bucket pairs 78; close distinct bucket pairs 15;
  cross-bucket candidate pairs 162; 240 candidate pairs vs 496 naive pairs).
  Proved by kernel `decide`:
  - `Pod5.scoped_check : p5CertCheck 10 7 scopedPoints scopedBuckets = true`
  - `Pod5.scoped_packing : p5Z7Packing 10 scopedPoints`
  - `Pod5.scoped_length : scopedPoints.length = 32`
  - `Pod5.scoped_exists : ∃ S : List (Z7Point 10), p5Z7Packing 10 S ∧ S.length = 32`

This is an honest scoped certificate, not a full M=134753 certificate.

## Full d10 M=134753 bucket statistics (exact)

`d=10`, `M=134753`, distinct points `134753`, all coordinates in `[0,6]`.
`same_pairs = sum_b |b|(|b|-1)/2`; `cross_pairs` counts unordered pairs of
close distinct buckets weighted by bucket sizes; `candidate_pairs =
same_pairs + cross_pairs`; last column is the ordered `B^2` key-scan size of
`p5BucketsCrossAll`. Data: `bucket_stats_full.json`; reproductions
`analyze_witness.py` (k=1..6) and `c_stats.log` (k=7..10).

| k | nonempty buckets B | max bucket | same pairs | close distinct bucket pairs | cross pairs | candidate pairs | B^2 key scan |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7 | 20174 | 1298611509 | 7 | 2592788090 | 3891399599 | 49 |
| 2 | 49 | 3295 | 186527485 | 196 | 1480843730 | 1667371215 | 2401 |
| 3 | 341 | 752 | 29465134 | 4407 | 681223179 | 710688313 | 116281 |
| 4 | 666 | 718 | 24375672 | 6661 | 227800773 | 252176445 | 443556 |
| 5 | 710 | 367 | 23645001 | 2014 | 5771384 | 29416385 | 504100 |
| 6 | 4577 | 55 | 3328798 | 39448 | 9224512 | 12553310 | 20948929 |
| 7 | 20482 | 10 | 424741 | 1112283 | 630407 | 1055148 | 419512324 |
| 8 | 122754 | 3 | 12015 | 2038637 | 2020623 | 2032638 | 15068544516 |
| 9 | 133253 | 2 | 1500 | 714026 | 711776 | 713276 | 17756362009 |
| 10 | 134753 | 1 | 0 | 0 | 0 | 0 | 18158371009 |

Key observations:

- Minimal candidate-pair count is **713,276 at k=9**; k=7 gives 1,055,148,
  k=8 gives 2,032,638, k=10 gives 0 candidate pairs (no two distinct points
  are prefix-close in all 10 coordinates — the certified packing property),
  but k=9 requires a **17.76 billion** B^2 key-adjacency scan and k=10
  **18.16 billion** in the Round-1 checker.
- Measured kernel cost on the scoped N=32, k=7 instance (240 candidate pairs,
  generic checker unchanged): fresh `lean` compile real **12.63 s**, user
  **4.72 s**. That is about 20 ms per candidate pair user time, so linear
  extrapolation gives hundreds to thousands of CPU-hours for full conflict
  checks alone, before the B^2 key scan and multi-megabyte elaboration.
- `build_scoped.py` is the generator recipe: reads the witness, groups
  points by `p5PrefixKey`, emits `p5Pt10`/per-k key literals, buckets,
  `scoped_check` by `decide`, and derives packing/existence from
  `p5CertCheck_sound`. It can be pointed at any new Pod-3 witness / `--n` /
  `--k` for a scoped module.

## Compile and strict verification evidence

Fresh compile from this directory:

```bash
/usr/bin/time -p /opt/homebrew/bin/lean qd-p5-w11.lean > compile.log 2> compile_time.txt
echo $? > exit_code.txt
```

- Lean 4.32.2, exit **0**, `compile.log` = 83 `#print axioms` lines, no
  warnings/errors; byte-identical to `axioms.log`. Real 12.63 s, user 4.72 s.
- Axiom distribution: 42 axiom-free, 8 propext-only, 26 propext+Quot.sound,
  7 propext+Classical.choice+Quot.sound; union subset of allowed axioms.

Strict v1.1.0 verifier with independent Lean replay, run from campaign root:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/qd-p5-w11/lean_manifest.json \
  --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/qd-p5-w11/verifier_result.json \
  > verifier.log 2>&1
```

Result: `ok: true`, status **verified**, accepted true,
`{"checked":1,"passed":1,"failed":0,"accepted_as_certificate":1}`, 352/352
checks passed, 83/83 parsed axioms matched, static scan clean, repeated Lean
replay exit 0. Verifier real **14.63 s**, user 5.50 s.

## SHA-256

| file | sha256 |
|---|---|
| `qd-p5-w11.lean` | `1cf5b3a9fbb380d83b3cc15ac27d8b893d608638ccb97c2ea7b85c3bd7aa00f2` |
| `compile.log` / `axioms.log` | `28c4e31467b1f1133f8d39428ce7e4b11e04419e740eee82deed208825f71615` |
| `lean_manifest.json` | `3ad3a6efdd598bd064cac8cffd5c849dce96bec68308f9f48745946626a97684` |
| `verifier_result.json` / `verifier.log` | `8abcfe776c39089f3edf764fba6f19318ca0d6cf0e4bb549398fdd36b99ffb0d` |

## Files

- `qd-p5-w11.lean` — Round-2 standalone primary (generic format/soundness +
  scoped d10 instantiation + all `#print axioms`).
- `compile.log`, `axioms.log`, `exit_code.txt`, `compile_time.txt`.
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest (83 decls).
- `verifier_result.json`, `verifier.log`, `verifier_time.txt`.
- `build_scoped.py`, `analyze_witness.py`, `bucket_stats.json`,
  `bucket_stats_full.json`, `c_stats.log`.
- `README.md`, `submission.json`.

## Blockers

Full M=134753 kernel certificate blocked by kernel reduction cost: measured
~20 ms/candidate pair user time; minimal 713,276 candidate pairs at k=9 plus
17.76B B^2 key-scan tests (k=7: 1,055,148 candidate pairs + 419.5M scan);
source-size/elaboration also large. Recommended path for full certificate:
sparse-neighbour/hierarchical checker avoiding B^2 scan and faster digit
conflict encoding, or algebraic/product-structure proof rather than pointwise
`decide`. Scoped instantiation and exact counts delivered.
