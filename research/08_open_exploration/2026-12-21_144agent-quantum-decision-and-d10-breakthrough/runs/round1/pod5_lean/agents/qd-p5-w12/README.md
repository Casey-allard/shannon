# qd-p5-w12 — cyclic-boundary and bucket-pair coverage library for `Z_7^d`

**Pod 5 (Lean 4.32.2 certification), Round 1.** Standalone, `Init`-only
development under
`runs/round1/pod5_lean/agents/qd-p5-w12/`.

## Status

**PROVED (Lean 4.32.2 kernel), strict v1.1.0 manifest VERIFIED.**
92 exported declarations in `qd-p5-w12.lean`, all quoted in `compile.log` /
`axioms.log` with `#print axioms`. Axiom union is exactly
`{propext, Classical.choice, Quot.sound}` (47 declarations are axiom-free,
29 use only `propext`, 13 use `propext` + `Quot.sound`, 3 use all three).
Zero `#eval`, zero `native_decide`, zero `sorry`/`admit`/`axiom`; imports are
only `Init` and `Init.Omega`; the verifier's static scan reports no forbidden
tokens. The strict v1.1.0 verifier replayed the module with `--trust=0` and
accepted it: `ok: true`, `status: verified`, 388/388 checks passed.

## Deliverables

| file | purpose |
|---|---|
| `qd-p5-w12.lean` | primary standalone Lean module (783 lines incl. `#print axioms`) |
| `compile.log` | fresh `/opt/homebrew/bin/lean qd-p5-w12.lean` output: 92 `#print axioms` lines, no warnings/errors |
| `axioms.log` | identical `#print axioms` capture |
| `exit_code.txt` | `0` |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest (`claim_id: pod5r1-qd-p5-w12`), all 92 declarations + parsed axioms |
| `verifier_result.json` | full strict verifier report (388 checks, 0 failed) |
| `verifier_stdout.txt` | captured verifier stdout |
| `make_manifest.py` | deterministic manifest builder using the shared verifier parsers |
| `submission.json` | machine-readable submission record |
| `README.md` | this file |

## What is proved

### 1. `Z/7` cyclic distance (`Pod5.cyc`)

`cyc (a b : Fin 7) : Nat := min |a-b| (7-|a-b|)` via `absDiff`, with the
prior-round modular `p5Cyc` included for compatibility.

* `cyc_eq_p5Cyc : cyc a b = p5Cyc 7 a.val b.val`
* `cyc_self : cyc a a = 0`, `cyc_symm : cyc a b = cyc b a`
* **Boundary characterisation** `cyc_lt_two_iff`:
  `cyc a b < 2 ↔ a = b ∨ b.val = (a.val + 1) % 7 ∨ a.val = (b.val + 1) % 7`
  (i.e. `b = a`, `b = a+1`, or `b = a-1` mod 7; wrap cases `6↔0` included).
* `cyc_lt_two_iff_eq_or_one`, `cyc_eq_zero_iff`, `cyc_eq_one_iff_adj`,
  `cyc_le_three`.
* Fast kernel test `cycCloseB a b := |a-b| ≤ 1 || |a-b| = 6`, with
  `cycCloseB_iff : cycCloseB a b = true ↔ cyc a b < 2`, plus `self`/`symm`.

### 2. Coordinatewise closeness and conflict

For `Point d := Fin d → Fin 7`:

* `Close p q := ∀ i, cyc (p i) (q i) < 2` — the closed coordinatewise
  adjacency predicate (reflexive and symmetric: `close_refl`, `close_symm`).
* `Conflict p q := p ≠ q ∧ Close p q` — conflict of an **unordered pair of
  distinct points**. It is symmetric (`conflict_symm`) and irreflexive
  (`conflict_irrefl : ¬ Conflict p p`), with projections `conflict_distinct`
  and `conflict_close`, and `not_conflict_of_not_close`,
  `not_conflict_of_eq`.
* Boolean point checker `closeB p q` with `closeB_iff : closeB p q = true ↔
  Close p q`, `closeB_self`, `closeB_symm`.

Terminology note: because `cyc a a = 0 < 2`, the bare coordinatewise test
`∀ i, cyc (p i)(q i) < 2` is reflexive; `Conflict` is the distinct-pair
relation that is irreflexive and that bucket-checker soundness needs.
`Packing` statements exclude `x = y` explicitly, matching this convention.

### 3. Prefix keys and the gap theorem

`Key k := Fin k → Fin 7`, `keyClose u v := ∀ i, cyc (u i)(v i) < 2`,
`keyCloseB` (Boolean, structural via `List.finRange`), and
`prefKey hk p : Key k` (first `k` coordinates of `p : Point d`, `hk : k ≤ d`).

* `keyCloseB_iff`, `keyClose_refl`, `keyClose_symm`
* `close_imp_prefix_keyClose`: `Close p q → keyClose (prefKey hk p) (prefKey hk q)`
* **Gap lemma** `not_keyClose_of_gap`:
  `2 ≤ cyc (u i) (v i) → ¬ keyClose u v`
* `not_close_of_prefix_gap`:
  `2 ≤ cyc ((prefKey hk p) i) ((prefKey hk q) i) → ¬ Close p q`
* `not_conflict_of_prefix_gap` (same for `Conflict`),
  `conflict_imp_prefix_keyClose`, `conflict_prefix_coord_lt_two`.

Thus a conflict can only occur between points whose prefix keys are
coordinatewise same-or-adjacent, i.e. share a candidate bucket pair.

### 4. One-coordinate canonical bucket pairs, including the wrap `(0,6)`

`canonPair a b` sorts two representatives numerically.

`cycBucketPairs : List (Fin 7 × Fin 7)` is the explicit 14-element list
```
[(0,0),(1,1),(2,2),(3,3),(4,4),(5,5),(6,6),
 (0,1),(1,2),(2,3),(3,4),(4,5),(5,6),(0,6)]
```
seven diagonal (same-bucket) pairs and the seven unordered cycle edges with
the wrap-around edge represented as `(0,6)` exactly once.

* `cycBucketPairs_length = 14`, `cycBucketPairs_nodup`
* `mem_cycBucketPairs_iff (a b) : (a,b) ∈ cycBucketPairs ↔ a.val ≤ b.val ∧ cyc a b < 2`
* `mem_cycBucketPairs_wrap` (and `sanity_mem_cycBucketPairs_wrap`): `(0,6)`
  is present and `(6,0)` is not (unique orientation)
* `canonPair_mem_cycBucketPairs : cyc a b < 2 → canonPair a b ∈ cycBucketPairs`
* `cycBucketPairs_cover`: any close unordered pair has a listed orientation
* `mem_cycBucketPairs_eq_canonPair`: any listed orientation representing
  `{a,b}` equals `canonPair a b`
* `cycBucketPairs_covers_uniquely`: conjunction of existence and uniqueness.

So every unordered pair of `Z/7` bucket keys with `cyc < 2` appears in
**exactly one** enumerated bucket pair.

### 5. General prefix-key canonical bucket-pair enumeration

`candidateBucketPairs {k} : List (Key k) → List (Key k × Key k)` is pure
structural recursion over the list `ks` of (nonempty) bucket keys:

```
candidateBucketPairs [] = []
candidateBucketPairs (u :: rest) =
  ((u :: rest).filter (fun v => keyCloseB u v)).map (fun v => (u, v))
    ++ candidateBucketPairs rest
```

It emits at most one orientation per unordered close pair: the key occurring
first in `ks` is the first component, and diagonal `(u,u)` is emitted once
per key. All of the following are proved:

* `mem_candidateBucketPairs_keyClose` — soundness (every emitted pair is close)
* `mem_candidateBucketPairs_mem` — both emitted keys occur in `ks`
* `mem_candidateBucketPairs_of_mem_keyClose` — completeness: if `u,v ∈ ks`
  and close, then `(u,v)` or `(v,u)` is emitted
* `mem_candidateBucketPairs_iff` — exact membership characterisation:
  `(u,v) ∈ candidateBucketPairs ks ↔ keyClose u v ∧ ((u = v ∧ u ∈ ks) ∨ Precedes u v ks)`
* `candidateBucketPairs_nodup : ks.Nodup → (candidateBucketPairs ks).Nodup`
* `candidateBucketPairs_exactly_one : ks.Nodup → u ∈ ks → v ∈ ks →
  keyClose u v →` either `u = v` and `(u,u)` is emitted, or `u ≠ v` and
  exactly one of `(u,v)`, `(v,u)` is emitted.
* **Point-level coverage**:
  - `conflict_imp_candidateBucketPairs_mem` — every `Conflict p q` whose
    prefix keys lie in `ks` is covered by an enumerated candidate pair;
  - `conflict_imp_candidateBucketPairs_exactly_one` — with `ks.Nodup`, the
    canonical unordered bucket pair of the two prefix keys is enumerated
    exactly once (diagonal if the keys agree).

Supporting list lemmas: `mem_of_mem_filter`, `filter_mem_iff`,
`nodup_filter`, `nodup_map_pair_left`, `mem_append_of_mem_left/right`,
`mem_of_precedes_left/right`, `not_precedes_both_of_nodup`.

### 6. Concrete `decide` sanity examples

Thirteen kernel-checked examples, e.g.
`sanity_cyc_wrap : cyc 6 0 = 1`, `sanity_cyc_opposite : cyc 0 3 = 3`,
`sanity_cyc_not_close_two : ¬ cyc 0 2 < 2`,
`sanity_mem_cycBucketPairs_wrap : (0,6) ∈ cycBucketPairs`,
`sanity_mem_cycBucketPairs_wrap_orientation : (6,0) ∉ cycBucketPairs`,
`sanity_canonPair_wrap : canonPair 6 0 = (0,6)`,
`sanity_keyCloseB_wrap : keyCloseB (key2 6 6) (key2 0 0) = true`,
`sanity_keyCloseB_gap : keyCloseB (key2 6 6) (key2 0 1) = false`,
`sanity_closeB_wrap`, `sanity_closeB_gap`, `sanity_close_wrap`, and a concrete
`candidateBucketPairs` head-membership example for the wrap-close keys
`(6,6)` and `(0,0)`.

## Build and verification

Fresh compile from this directory:

```
/opt/homebrew/bin/lean qd-p5-w12.lean > compile.log 2>&1
echo $? > exit_code.txt
```

Result: exit code **0**, 92 `#print axioms` lines, zero warnings. Manifest
build: `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest.py`.

Strict verifier (from campaign root):

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w12/lean_manifest.json \
  --rerun-lean --json-out runs/round1/pod5_lean/agents/qd-p5-w12/verifier_result.json
```

Result: `version 1.1.0`, `ok: true`, `status: verified`,
`summary: {"checked":1,"passed":1,"failed":0,"accepted_as_certificate":1}`,
388 checks all passing (static forbidden-token scan clean, Init-only imports,
source provenance for all 92 declarations, `--trust=0` kernel replay,
captured axioms match replay, all axioms within
`{propext, Classical.choice, Quot.sound}`).

## Blockers

None.
