# qd-p5-w11 — generic prefix-bucket certificate format and soundness (Lean 4.32.2)

**Pod 5 Round 1** · agent `qd-p5-w11` · task `generic_new_record_bucket_certificate`

## Result

`qd-p5-w11.lean` defines a general, `Init`-only certificate format for a
finite discrete packing in `Z_7^d` (any dimension `d`, any prefix length `k`)
and proves that its computable bucket checker is sound:

```lean
theorem Pod5.p5CertCheck_sound (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k))
    (h : p5CertCheck d k points bs = true) :
    p5Z7Packing d points
```

Thus a generated module for a new Pod-3 record only needs the witness data
(`points` and the prefix buckets `bs`) plus one kernel `decide`:

```lean
theorem newRecord_check : p5CertCheck d k newRecordPoints newRecordBuckets = true := by decide
theorem newRecord_packing :
    p5Z7Packing d newRecordPoints :=
  p5CertCheck_sound d k newRecordPoints newRecordBuckets newRecord_check
```

No per-witness proof script is needed beyond the data and `decide`; the generic
soundness theorem is proved once here for arbitrary `d`, `k`.

All 88 exported declarations are audited by `#print axioms` in `compile.log`
(also copied to `axioms.log`). The axiom union is exactly
`{propext, Classical.choice, Quot.sound}`; no other axiom appears. Imports are
`Init` and `Init.Omega` only. There is no `#eval`, no `native_decide`, and no
`sorry`/`admit`/`axiom`; the strict v1.1.0 static scan is clean.

## Certificate format

Canonical point and packing predicates (reused from the prior Pod-5 modules):

```lean
def Z7Point (d : Nat) := Fin d → Fin 7

def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2

def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y
```

The prefix key of a point is computed from the first `k` coordinates:

```lean
def p5PrefixKey (d k : Nat) (x : Z7Point d) : Fin k → Fin 7 :=
  fun i => if h : i.val < d then x ⟨i.val, h⟩ else ⟨0, by decide⟩

structure Bucket (d k : Nat) where
  key : Fin k → Fin 7
  pts : List (Z7Point d)
```

Coordinates `i ≥ d` (only possible if `k > d`) are fixed to `0`; the generic
soundness proof holds for **every** `k : Nat`, including `k > d`. In practice
one chooses `0 < k ≤ d`.

A certificate for `points : List (Z7Point d)` is a list
`bs : List (Bucket d k)`. It is checked by

```lean
def p5CertCheck (d k : Nat) (points : List (Z7Point d))
    (bs : List (Bucket d k)) : Bool :=
  bs.all (fun b => p5BucketNonempty b) &&
  bs.all (fun b => p5BucketKeyOk d k b) &&
  bs.all (fun b => p5PairwiseOk d b.pts) &&
  p5BucketKeysDistinct bs &&
  p5BucketsCrossAll d k bs &&
  p5ListEq d (p5Flat bs) points
```

The six conjuncts implement the required conditions:

| Condition | Checker component | Meaning |
|---|---|---|
| (i) stored key = computed prefix key | `p5BucketKeyOk d k b` (`b.pts.all (fun x => p5KeyEq (p5PrefixKey d k x) b.key)`) | every point in bucket `b` has prefix key `b.key` |
| (ii)/(iv) every bucket captured, complete bookkeeping | `p5ListEq d (p5Flat bs) points` plus `p5BucketNonempty b` | concatenating the nonempty buckets reproduces the original list exactly, in order |
| (iii) close prefix keys ⇒ cross pairs nonconflicting | `p5BucketsCrossAll d k bs` | for every ordered pair of bucket entries `b,c`: if the prefix keys are not close the pair is skipped; if the keys are equal (same entry) the pair is skipped; otherwise `p5CrossOk d k b c` checks that every `x ∈ b.pts`, `y ∈ c.pts` satisfies `p5ConflictB d x y = false` |
| same-bucket pairs | `p5PairwiseOk d b.pts` | every pair of distinct positions in a bucket is nonconflicting; since conflict is reflexive this also forces `b.pts.Nodup` |
| no duplicate bucket keys | `p5BucketKeysDistinct bs` | distinct bucket entries have distinct prefix keys (a bucket map, not a multiset) |

`p5ConflictB d x y` is the computable Bool test
`(List.finRange d).all (fun i => decide (p5Cyc 7 (x i).val (y i).val < 2))`,
and `p5ConflictB_iff` proves it equivalent to `p5Z7Conflict d x y`.
`p5ListEq` is a structural pointwise equality for `Z7Point`, avoiding any
function-type `DecidableEq`/`BEq` requirement in the kernel.

### Certificate generation recipe

For a witness point list `points : List (Z7Point d)` and chosen prefix length `k`:

1. For each point `x`, compute `p5PrefixKey d k x : Fin k → Fin 7`.
2. Group the points by this key, preserving the original order within each
   group and emitting buckets in first-occurrence order of keys. Every emitted
   bucket is nonempty and bucket keys are distinct.
3. Emit `points` and this bucket list `bs` as the certificate data.
4. Prove `p5CertCheck d k points bs = true` by `decide` (a single kernel
   reduction) and apply `p5CertCheck_sound`.

Because `p5ListEq` requires the flattened bucket order to equal `points`, the
generator should either emit `points` as the bucket-concatenation order or
permute `points` accordingly. No `native_decide`, `#eval`, or external oracle
is involved.

## Soundness proof structure

Key support lemmas (all generic in `d`, `k`):

- `p5ConflictB_iff`, `p5ConflictB_self`, `p5ConflictB_symm`,
  `p5CloseB_mem_around`.
- `p5Prefix_close_of_conflict`:
  if `p5Z7Conflict d x y` then
  `p5ConflictB k (p5PrefixKey d k x) (p5PrefixKey d k y) = true`.
- `p5Separated_nonconflict` (contrapositive):
  if the two prefix keys are **not** close, then `x` and `y` are
  nonconflicting. This is the separating-coordinate guarantee for pairs in
  non-close buckets.
- `p5PairwiseOk_sound`: a passing same-bucket check gives `Nodup` and
  pairwise nonconflict.
- `p5BucketKeyOk_spec`, `p5CrossOk_spec`, `p5BucketKeysDistinct_spec`,
  `p5BucketsCrossAll_spec`: unpacking each Bool check.
- `p5Flat_nodup`: completed buckets with distinct keys and passing
  same-bucket checks flatten to a `Nodup` list.
- `p5CertCheck_unpack`: all six conjuncts as hypotheses.

`p5CertCheck_sound` then takes two distinct points `x ≠ y` in `points`,
unpacks them via `List.mem_flatMap` into buckets `b, c`:
if `b = c`, the same-bucket soundness lemma applies; if `b ≠ c` and the two
bucket keys are close, the cross-bucket check applies; if the keys are not
close, `p5Separated_nonconflict` applies through the key-equality check.
`Nodup` comes from `p5Flat_nodup` and `p5ListEq_iff`.

## Complexity accounting (generic structural lemmas)

All in `Pod5`, arbitrary `d` and `k`:

- `p5Tri : Nat → Nat` is the recursive triangular number.
- `p5PairChecks d xs` counts the same-bucket conflict tests;
  `p5PairChecks_eq_tri` proves `p5PairChecks d xs = p5Tri xs.length`.
- `p5CandidatePairs d k bs` counts the candidate unordered pairs examined by a
  passing bucket walk: all same-bucket pairs plus cross products
  `|b|·|c|` for each bucket pair whose prefix keys are close.
  `p5CandidatePairs_le_tri_flat` and `p5CertCheck_candidatePairs_le` prove it
  is never larger than the full pair count:
  `p5CandidatePairs d k bs ≤ p5Tri points.length` (and
  `≤ p5Tri (p5Flat bs).length`).
- `p5CertCheck_buckets_le`: every passing certificate has
  `bs.length ≤ points.length`, so there are at most `M` nonempty buckets
  (O(M) buckets).
- Neighbor enumeration: `p5Around a` lists the three values within cyclic
  distance `< 2` of `a` on `Z/7`; `p5Neighbors k a` is the product of those
  three choices over the `k` prefix coordinates.
  `p5Neighbors_length` gives `(p5Neighbors k a).length = 3 ^ k`, and
  `p5Neighbors_complete` proves every `b` with
  `p5ConflictB k a b = true` occurs in `p5Neighbors k a`: only the `3^k`
  offset-neighbour keys of a bucket key can be adjacent.
- `p5CloseBucketCount_le`: for any bucket `a` in a certificate satisfying
  `p5BucketKeysDistinct`, at most `3^k` buckets have keys close to `a.key`.
- `p5NeighborBucketCount_le` and `p5CertCheck_neighbor_count_le`: the total
  number of ordered close-bucket incidences is at most
  `bs.length * 3^k ≤ points.length * 3^k`, i.e. O(M) for fixed `k`.

So the checker inspects only same-bucket pairs and cross pairs between
prefix-adjacent buckets; for fixed `k` and bounded bucket occupancy this is
linear in `M` candidate pair work, and in all cases the candidate count is
bounded by the full pair count. (No worst-case sub-quadratic claim is made
when a single bucket can contain a large fraction of `M`.)

## Small concrete instantiated example (`decide`-checked)

`p5ExamplePoints` is a 12-point packing in `Z_7^3` with `k = 2`, split into
8 nonempty buckets by the first two coordinates. It includes same-bucket pairs
(buckets of sizes 2 and 3) and close distinct prefix-bucket pairs, so every
branch of `p5CertCheck` is exercised.

- `p5Example_candidatePairs : p5CandidatePairs 3 2 p5ExampleBuckets = 16`
  (vs 66 naive unordered pairs) — checked by `decide`.
- `p5Example_check : p5CertCheck 3 2 p5ExamplePoints p5ExampleBuckets = true`
  — checked by `decide`.
- `p5Example_packing : p5Z7Packing 3 p5ExamplePoints` via
  `p5CertCheck_sound`.
- `p5Example_length : p5ExamplePoints.length = 12` — `decide`.
- `p5Example_exists : ∃ S : List (Z7Point 3), p5Z7Packing 3 S ∧ S.length = 12`.

This is only a small format/soundness smoke test; it does not claim any new
record beyond 12 points in `Z_7^3`. Full d5 M367, d6 M1120 and d10 M134705
kernel certificates are separate seat tasks; this module supplies the generic
generator/checker theorem they can instantiate with data + `decide`.

## Compile and verification evidence

Fresh compile from this directory:

```bash
/opt/homebrew/bin/lean qd-p5-w11.lean > compile.log 2>&1
echo $? > exit_code.txt
```

- Lean 4.32.2 (`/opt/homebrew/bin/lean`), exit code **0**.
- `compile.log` = 88 `#print axioms` lines, no warnings/errors; byte-identical
  to `axioms.log`. Timing: real **1.46 s**, user 1.89 s, sys 0.22 s
  (`compile_time.txt`).
- Axiom distribution over 88 declarations: 43 axiom-free, 8 `{propext}`,
  30 `{propext, Quot.sound}`, 7 `{propext, Classical.choice, Quot.sound}`.
  All subsets of `{propext, Classical.choice, Quot.sound}`.

Strict v1.1.0 manifest verification with independent Lean replay, run from
the campaign root:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w11/lean_manifest.json \
  --rerun-lean --json-out runs/round1/pod5_lean/agents/qd-p5-w11/verifier_result.json \
  > verifier.log 2>&1
```

Result: `ok: true`, status **verified**, `accepted: true`,
`{"checked": 1, "passed": 1, "failed": 0, "accepted_as_certificate": 1}`,
all 372 checks passed, parsed axioms 88/88 matching the manifest, static scan
clean, Init-only imports. Timing: real **2.03 s** (`verifier_time.txt`).
`verifier.log` is the captured JSON report (byte-identical to
`verifier_result.json`).

## SHA-256

| file | sha256 |
|---|---|
| `qd-p5-w11.lean` | `1f618b3d5335e38004dde4a808c0eff0e7fca52329f7fd6c71b704bb9bd5b278` |
| `compile.log` / `axioms.log` | `863acea415034123c85c28ef56394af456ecb4c79dcc3a89e0eaca3ef1685942` |
| `lean_manifest.json` | `28950dbf7b5b7a8bd7ce3b15fbeccc2f5d1e2aee3602dbfe6cedcd6becbcba03` |
| `verifier_result.json` / `verifier.log` | `2c69e478feaba2c567302215c142d06e5c488a47de3755d78e85abfb90b86256` |

## Files

- `qd-p5-w11.lean` — standalone module (Init + Init.Omega), 959 lines:
  generic definitions, checker, soundness, complexity lemmas, example, and
  `#print axioms` for all 88 exported declarations.
- `compile.log`, `axioms.log`, `exit_code.txt`, `compile_time.txt`.
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest.
- `verifier_result.json`, `verifier.log`, `verifier_time.txt`.
- `README.md`, `submission.json`.

## Blockers

None for this assigned generic-format task. Scope note: this module proves the
generic checker soundness and the small 12-point example; it does not itself
instantiate full d5/d6/d10 witness data.
