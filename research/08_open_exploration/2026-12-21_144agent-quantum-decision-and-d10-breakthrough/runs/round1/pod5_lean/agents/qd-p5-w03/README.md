# qd-p5-w03 — independent O(M) bitset kernel certificate for d = 5, M = 367

**Status: PROVED (pure Lean 4.32.2 kernel; exit 0; strict v1.1.0 verifier
`verified`).** Full 367-point seed packing, not a subset claim.

## Result (exact Lean theorem)

```lean
theorem QdP5W03.p5M367_packing :
    ∃ S : List (QdP5W03.Z7Point 5), QdP5W03.p5Z7Packing 5 S ∧ S.length = 367
```

Witness: `QdP5W03.p5Seed367`, which is literally all 367 rows of
`seeds/d5_M367.txt` in the original file order (checked programmatically:
367/367 points, exact order match, 367 distinct points; seed sha256
`d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`).

Supporting kernel theorems:

- `QdP5W03.p5Seed367_check : p5FastCheck p5Seed367 = true := by decide`
- `QdP5W03.p5Seed367_length : p5Seed367.length = 367 := rfl`
- `QdP5W03.p5Seed367_packing : p5Z7Packing 5 p5Seed367`
- `QdP5W03.p5FastCheck_sound : ∀ S, p5FastCheck S = true → p5Z7Packing 5 S`

`p5Z7Packing d S` is the Pod-5 canonical predicate: `S.Nodup` and every
distinct pair has some coordinate with cyclic distance `≥ 2` on `Z_7`.

## Independent O(M) method (no pairwise testing, no `native_decide`)

This is a bitset conflict-ball checker, independent in implementation from
the naive pairwise `decide` checkers and from slice/prefix bucket checkers.

1. Encode each point by the base-7 integer
   `p5Enc x = x0 + 7*x1 + 49*x2 + 343*x3 + 2401*x4` in `[0, 7^5) = [0, 16807)`.
2. For each point `x`, `p5Ball x` is a 16807-bit `Nat` mask built in five
   coordinate steps `p5Step`: each step ORs three shifts of the current mask
   (cyclic predecessor / self / successor digit), so the ball has exactly
   `3^5 = 243` set bits (bits of points conflicting with `x`, including `x`).
3. `p5Bits S = foldl (or) 0 (1 <<< p5Enc x)`;
   `p5Conflicts S = foldl (or) 0 (p5Ball x ^^^ (1 <<< p5Enc x))`.
4. `p5FastCheck S = p5Sorted (S.map p5EncSort) && ((p5Conflicts S &&& p5Bits S) == 0)`.
   `p5EncSort` is the lexicographic encoding (first coordinate most
   significant); the seed is already in that order, so one adjacent
   sortedness pass gives distinctness via injectivity lemmas proved by `omega`.
5. Soundness `p5FastCheck_sound` follows from `p5Ball_testBit`
   (`(p5Ball x).testBit (p5Enc y) = true ↔ p5Z7Conflict 5 x y`),
   `p5Bits_spec`, `p5Conflicts_spec`, `p5Ball_self`, `p5Enc_inj`,
   `p5EncSort_inj`, `p5Sorted_nodup`.

### Pair-count / work measurements (`candidate_stats.json`, scripts/candidate_stats.py)

The bitset checker enumerates **zero** point pairs. For comparison, the seed
has 67,161 unordered pairs and prefix-bucket candidate counts:

| prefix k | candidate pairs | nonempty buckets | max bucket | within-bucket pairs |
|---:|---:|---:|---:|---:|
| 1 | 28,681 | 7 | 54 | 9,443 |
| 2 | 12,172 | 49 | 9 | 1,206 |
| 3 | 4,973 | 278 | 3 | 90 |
| 4 | 1,666 | 366 | 2 | 1 |
| 5 | 0 (conflicts) | — | — | — |

The bitset computation instead performs 367 ball builds (5 steps × 3
shifts/ORs on ~16807-bit `Nat`s = 263 machine words) and two 367-step folds.

## Axioms (`axioms.log` = `compile.log`, 41 `#print axioms` lines)

Axiom union = `{propext, Quot.sound}` (subset of allowed
`{propext, Classical.choice, Quot.sound}`; `Classical.choice` is unused).
Counts: 34 declarations `[propext, Quot.sound]`, 4 `[propext]`
(`p5Enc1_lt`, `p5Sorted_lt_all`, `p5Sorted_nodup`, `p5Seed367_check`),
3 axiom-free (`p5Allowed_iff`, `p5Cyc7_self`, `p5Seed367_length`).
Complete per-declaration map: `lean_manifest.json`. No `sorryAx`, no
`Lean.ofReduceBool`, no custom axioms.

## Compile

Command (from this directory):

```
/opt/homebrew/bin/lean qd-p5-w03.lean > compile.log 2> compile.time
```

- Lean 4.32.2, `/opt/homebrew/bin/lean`, **exit code 0**.
- Full-file compile time (`compile.time`, `/usr/bin/time -p`):
  `real 34.98`, `user 5.71`, `sys 0.59` s.
- Isolated checker-only probe (definitions + 367-row seed +
  `theorem check := by decide`, no proof library; `scratch/timing_probe.lean`):
  exit 0, `real 12.87`, `user 2.29`, `sys 0.72` s (wall time varies with
  machine load; no `#eval` anywhere in the primary).
- No `#eval`, no `native_decide`, no `sorry`/`admit`/`axiom`; imports only
  `Init` and `Init.Omega`.

## Strict v1.1.0 verifier

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w03/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round1/pod5_lean/agents/qd-p5-w03/verifier_result.json
```

Result: exit 0, version 1.1.0, `ok: true`, `status: "verified"`,
summary `{checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`.
Static scan found zero forbidden tokens; imports `Init`, `Init.Omega` only;
fresh pinned-Lean replay printed all 41 declarations and matched the captured
axioms. Full stdout/JSON: `verifier_stdout.txt`, `verifier_result.json`.

## Files

- `qd-p5-w03.lean` — complete standalone Lean module (41 exported
  declarations audited with `#print axioms`).
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
  (`claim_id: pod5r1-qd-p5-w03`).
- `compile.log`, `axioms.log`, `exit_code.txt`, `compile.time`.
- `verifier_result.json`, `verifier_stdout.txt`.
- `candidate_stats.json`, `scripts/candidate_stats.py`,
  `scripts/make_manifest.py`.
- `scratch/` — development probes (`timing_probe.lean`, `bits1..4.lean`,
  `proto.lean`); not part of the certificate.

## Honest scope / limits

- This proves the **existing finite seed** `d=5, M=367` packing (all 367
  points). It is a certification result, not a new record:
  `367^(1/5) ≈ 3.257865966783516 < 3.2588407547461085`, so it does **not** beat the
  certified `Theta(C7)` baseline (the d=5 threshold is 368) and makes no
  asymptotic or new lower-bound claim.
- No statement beyond `p5Z7Packing 5 p5Seed367` (and the generic soundness
  theorem for the checker) is claimed.
- Closed-bucket upper-bound mechanisms: N/A (lower-bound formalization).
- Falsifier: any duplicate or conflicting pair among the 367 seed rows would
  refute the theorem; programmatic exact check finds none.
- No blockers for the assigned deliverable.
