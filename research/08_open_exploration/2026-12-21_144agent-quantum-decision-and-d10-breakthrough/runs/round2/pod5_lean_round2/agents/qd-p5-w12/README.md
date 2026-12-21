# qd-p5-w12 — Round 2: d=10 prefix-bucket coverage extension, warp coverage, and 9-fiber rectangle audit

**Pod 5 (Lean 4.32.2 certification), Round 2, Priority B.** Work under
`runs/round2/pod5_lean_round2/agents/qd-p5-w12/` only.

## Status

- **Lean 4.32.2 primary: COMPILED, exit 0, strict v1.1.0 manifest VERIFIED.**
  114 exported declarations audited with `#print axioms` in `compile.log` /
  `axioms.log` (56 axiom-free; 37 only `propext`; 17 `propext`+`Quot.sound`;
  4 all `{propext, Classical.choice, Quot.sound}`). Union is
  `{propext, Classical.choice, Quot.sound}`. Imports only `Init` and
  `Init.Omega`. Zero `#eval`, zero `native_decide`, zero `sorry`/`admit`/
  `axiom`; static forbidden-token scan clean.
  The manifest lists all 92 theorem/lemma declarations (prior-agent convention;
  the verifier's baseline check compiles `#print axioms` under `import Init`
  and Lean stops after 100 unknown-constant errors, so the 114-declaration
  print log is represented by the 92 theorem declarations in the manifest).
  Verifier replay with `--rerun-lean`: `ok: true`, `status: verified`,
  `summary {checked:1, passed:1, failed:0, accepted_as_certificate:1}`,
  388/388 checks passed.
- **Concrete witness audit: exact Python structural audit VERIFIED** for the
  nine first-half fiber rectangles of `witness_d10_M134753_canonicalPS.json`
  (sha256 `661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94`).
  This is an exact integer Python audit (205k+ factor/cross pair checks),
  **not** a full Lean kernel certificate of M=134753; the Lean primary's
  contribution to the witness is the numeric fiber profile theorem plus the
  generic prefix-bucket coverage library that a concrete checker uses.
- **Honest scope:** M=134753 equals the prior BPZ d=10 record and is 340 below
  the d=10 baseline-beating threshold 135093 (`134753^(1/10)=3.2580207373`).
  No new record, no baseline/corridor move, no full Lean certificate of the
  134753 witness in this seat's module.

## Deliverables

| file | purpose |
|---|---|
| `qd-p5-w12.lean` | Round-2 standalone Lean module (982 lines incl. 114 `#print axioms` lines) |
| `compile.log` | fresh `/opt/homebrew/bin/lean qd-p5-w12.lean`: 114 `#print axioms` lines, no warnings/errors |
| `axioms.log` | identical axiom capture |
| `exit_code.txt` | `0` |
| `lean_manifest.json` | strict v1.1.0 `lean_module` manifest, `claim_id: pod5r2-qd-p5-w12`, 92 theorem declarations + exact parsed axioms |
| `verifier_result.json` / `verifier_stdout.txt` | strict verifier replay receipt (388 checks, 0 failed) |
| `make_manifest.py` | deterministic manifest builder using shared verifier parsers |
| `audit_fibers_9rect.py` | exact Python audit of the 9 first-half fiber rectangles |
| `fiber9_audit.log` / `fiber9_audit.json` / `fiber9_data.json` | captured audit result, machine summary, and the 9 explicit `(X_i,F_i)` factor sets |
| `submission.json` | machine-readable submission record |
| `README.md` | this file |

## 1. Lean extension of the Round-1 cyclic/bucket library

The complete Round-1 library (`cyc` on `Fin 7`, `cyc_lt_two_iff`, `Close` /
`Conflict` symmetry and irreflexivity, prefix gap lemmas, `cycBucketPairs`,
`candidateBucketPairs`, exact-once coverage, list helpers, sanity examples) is
retained unchanged in namespace `Pod5`. New Round-2 declarations:

### 1.1 Dimension-generic coordinate/warp coverage (ready for any new record)

* `conflict_coord_bucketPair_exactly_one` — for any `d`, conflicting
  `p q : Point d`, and any coordinate `i : Fin d`, `canonPair (p i) (q i)` is
  in `cycBucketPairs` and every listed orientation representing
  `{p i, q i}` equals it (exactly one unordered bucket pair).
* `wrap_coord_canonPair` — coordinates `0` and `6` (either order) have
  canonical bucket pair `(0,6)`, which occurs in `cycBucketPairs`.
* `conflict_coord_wrap_mem` — conflict-aware wrap coverage: for any
  conflicting pair and coordinate with values `0,6`, the coordinate is close,
  its canonical bucket pair is `(0,6)`, and `(0,6) ∈ cycBucketPairs`.
* `conflict_coord_canonPair_mem` — in every coordinate a conflicting pair's
  canonical bucket pair is in `cycBucketPairs` (in particular all ten
  coordinates of `Z_7^10`).

### 1.2 `d = 10` prefix-bucket instantiations

* `d10_conflict_bucket_candidate_mem {k} (hk : k ≤ 10)` — for every prefix
  length `k ≤ 10`, conflicting points whose prefix keys lie in `ks` have at
  least one orientation `(prefKey hk p, prefKey hk q)` or its reverse in
  `candidateBucketPairs ks`.
* `d10_conflict_bucket_candidate_exactly_one` — with `ks.Nodup`, the
  canonical unordered bucket pair is enumerated exactly once (diagonal if the
  prefix keys agree).
* Named prefix instantiations: `d10_conflict_bucket_k1_mem` (single-coordinate
  buckets, same/adjacent pairs including wrap `(0,6)`),
  `d10_conflict_bucket_k3_mem`,
  `d10_fiber5_conflict_prefix_close`, `d10_fiber5_conflict_candidate_mem`,
  `d10_fiber5_conflict_coord_lt_two` (prefix length 5 = first-half fibers of
  the nine-rectangle decomposition).

### 1.3 Nine first-half fiber rectangle numeric profile

`audit_fibers_9rect.py` recovers exactly 9 distinct fibers over the first five
coordinates. The pair `(|X_i|, |F_i|)` for the nine classes is
`[(32,367),(327,359),(3,348),(5,341),(5,26),(3,19),(290,8),(26,8),(19,8)]`.
The Lean module records:

* `fiber9Profile : List (Nat × Nat)` and `totalPairWeight`;
* `fiber9Profile_length : fiber9Profile.length = 9`;
* `fiber9Profile_weight : totalPairWeight fiber9Profile = 134753`;
* `fiber9Profile_below_d10_threshold : totalPairWeight fiber9Profile < 135093`;
* `fiber9Profile_shortfall : 135093 - totalPairWeight fiber9Profile = 340`.

This is an arithmetic profile audit only; the exact witness union/independence
checks are in Section 2 (Python), and a full Lean kernel certificate of the
134753 witness is not claimed by this module.

### 1.4 Concrete `d = 10` `decide` sanity examples

`pt10const`, `sanity_d10_close_const_wrap`, `sanity_d10_conflict_const_wrap`,
`sanity_d10_wrap_coord_canonPair`, `sanity_d10_wrap_coverage_ready` (the
constant `6^10` and `0^10` points conflict, coordinate 0 gives canonical wrap
pair `(0,6)`, and every one of the ten coordinates has its canonical pair in
`cycBucketPairs`).

## 2. Exact Python audit of the nine fiber rectangles (M=134753)

`audit_fibers_9rect.py` reads the read-only witness
`runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json`,
checks sha256 `661c3bf2...1e94`, d=10, M=134753, 134753 distinct in-range
points, and groups points by the first five coordinates. Exactly **9 distinct
nonempty fibers** occur (710 distinct first-half keys). For each fiber set
`F`, the keys `X = {x : fiber(x) = F}` satisfy `points = ⊔_i X_i × F_i`:

| class | `|X_i|` | `|F_i|` | `|X_i|·|F_i|` |
|---:|---:|---:|---:|
| 0 | 32 | 367 | 11,744 |
| 1 | 327 | 359 | 117,393 |
| 2 | 3 | 348 | 1,044 |
| 3 | 5 | 341 | 1,705 |
| 4 | 5 | 26 | 130 |
| 5 | 3 | 19 | 57 |
| 6 | 290 | 8 | 2,320 |
| 7 | 26 | 8 | 208 |
| 8 | 19 | 8 | 152 |
| **sum** | | | **134,753** |

Verified exactly (all integer arithmetic):

* the nine `X_i` are pairwise disjoint and total 710 keys;
* the union of the nine Cartesian rectangles is **exactly** the 134,753-point
  witness set (no missing/extra point);
* every `X_i` and every `F_i` is an independent set in `Z_7^5` (cycladic
  `L∞` conflict = cyclic distance `< 2` in all five coordinates);
* all 36 unordered pairs of rectangles are cross-free: 26 are separated by
  the `X` side only, 10 by the `F` side only, 0 need both; every pair has at
  least one cross-independent side;
* `134,753 < 135,093` (shortfall 340; not a baseline beat).

Explicit sorted `(X_i, F_i)` lists are saved in `fiber9_data.json` for reuse by
a subsequent concrete Lean certificate compiler.

## 3. Build and verification commands

Fresh compile from this directory:

```
/opt/homebrew/bin/lean qd-p5-w12.lean > compile.log 2>&1
echo $? > exit_code.txt
```

Result: exit code **0**; `compile.log` has 114 `#print axioms` lines and no
other lines. Manifest:
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest.py`.

Strict verifier from campaign root:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/qd-p5-w12/lean_manifest.json \
  --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/qd-p5-w12/verifier_result.json
```

Result: `version 1.1.0`, `ok: true`, `status: verified`,
`summary: {"checked":1,"passed":1,"failed":0,"accepted_as_certificate":1}`,
388/388 checks passed (static scan clean, Init-only imports, provenance for all
92 manifest declarations, `--trust=0` replay, captured axioms match replay, all
axioms within `{propext, Classical.choice, Quot.sound}`).

Python audit:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round2/pod5_lean_round2/agents/qd-p5-w12/audit_fibers_9rect.py
```

Result: `RESULT: VERIFIED (9 fiber rectangles)`; full captured output in
`fiber9_audit.log`.

## Blockers

None. Full concrete Lean kernel certification of M=134753 is not claimed here
(it is a separate certificate-compilation task; this seat supplies the generic
d=10 prefix coverage library, warp/new-record coverage, numeric profile audit,
and exact 9-fiber factor data).
