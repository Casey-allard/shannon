# lq-p6-w01 — Discrete `Z_7^d` verifier reference and edge cases

**Pod:** `pod6_verifier` · **Task:** `w01` · **Status:** complete; no blockers.

This directory is the complete self-contained reference for the
`WITNESS_FORMAT.md` discrete witness format: strict validation rules, two
independent exact zero-conflict methods, deterministic tests, and a read-only
agreement measurement on all five campaign seed files. Everything written by
this agent is under this directory.

## Files

| file | purpose |
|---|---|
| `discrete_z7_verifier.py` | self-contained reference module (stdlib only): strict JSON, validation, Method A bitmask, Method B direct, exact `Fraction` baseline thresholds, seed parser, CLI |
| `test_discrete_z7_verifier.py` | deterministic test suite (40 checks covering d=1..16, all validation rules, edge cases, determinism, CLI) |
| `measure_seeds.py` | read-only measurement of Method A vs Method B on all five full seed files plus 10 seed-derived conflict mutations |
| `outputs/test_results.json` | machine-readable test results (`summary`: 40/40 passed) |
| `outputs/selftest_output.txt` | captured test run stdout (`SUMMARY 40/40 passed`, exit 0, empty stderr) |
| `outputs/module_selftest_output.txt` | captured `discrete_z7_verifier.py --selftest` (`SUMMARY 5/5 passed`, exit 0) |
| `outputs/seed_agreement.json` | full per-seed agreement report + timings |
| `outputs/seed_agreement_output.txt` | captured seed measurement stdout (`SUMMARY 21/21 checks passed`, exit 0) |
| `outputs/shared_verifier_audit.txt` | read-only audit notes for `checks/verify_lower_and_quantum.py` discrete checks |
| `submission.json` | campaign evidence-contract submission |

## Exact recommended validation rules (all hard errors)

1. **Transport:** UTF-8 (strict, no BOM) JSON; strict JSON only — reject
   `NaN`/`Infinity`/`-Infinity`, duplicate object keys, trailing data, malformed
   text. Top-level value must be a JSON object.
2. **`witness_id`:** non-empty string after `strip()`. Cross-file uniqueness is a
   campaign-registry check (`verify_paths`-level), not a per-file property.
3. **`kind`:** exact string `"discrete_z7"`.
4. **`d`:** exact integer (`type(x) is int`; reject `bool`, `float` such as
   `5.0`, strings, `null`), `1 <= d <= 16`.
5. **`claimed_M`:** exact integer (reject `bool`, `float`, strings, `null`),
   `claimed_M >= 0`, and `claimed_M == len(points)` exactly.
6. **`points`:** JSON array; every entry is a JSON array of exactly `d` exact
   integers (reject `bool`, `float`, `1e0`, strings, `null`, nested arrays,
   objects), each in `[0, 6]`. A coordinate-length mismatch is an error.
7. **Unique rows:** all point vectors pairwise distinct. Duplicate vectors are
   reported explicitly by `(index, first_index)`; they are also conflicting
   pairs in both methods, so duplicates are rejected by two independent paths.
8. **`source`:** JSON object with non-empty string fields `pod`, `agent`,
   `method` (extra source keys allowed).
9. **`notes`:** optional; if present must be a string (no silent type coercion).
10. **Unknown top-level fields:** allowed (forward compatibility).
11. **Zero-conflict:** every unordered point pair has at least one coordinate
    with cyclic distance `min(|a-b|, 7-|a-b|) >= 2`. Both methods must return
    zero conflict pairs *and* agree pair-for-pair.
12. **`ok`** means format-valid **and** zero-conflict verified. A lower-bound
    record additionally requires the exact rational test
    `Fraction(claimed_M) > Fraction("3.2588407547461085") ** d`. A valid
    zero-conflict witness that does not beat the baseline is still `ok`, but it
    is not a bound improvement.

Exact minimal integer `M` with `M > (3.2588407547461085)^d`, computed with
`Fraction` (matches `TARGETS.md` for d=5..16):

`d: 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16`

`min M: 4, 11, 35, 113, 368, 1198, 3904, 12721, 41455, 135093, 440246, 1434689, 4675422, 15236456, 49653182, 161811813`

## Two independent exact conflict methods

**Method A — big-integer bitmask (`conflict_pairs_bitmask`, also
`has_conflict_bitmask`).** Bitsets are over **point indices** (M bits), not over
the ambient `7^d` vertex grid, so memory is `O(7·d·M)` bits and does not
allocate `7^d` bits. For each coordinate `i` and residue `r`, a Python
arbitrary-precision int stores which points have coordinate `r`. For point `j`
with value `r`, the points whose `i`-th coordinate is cyclically within 1 are
`mask[i][(r-1)%7] | mask[i][r] | mask[i][(r+1)%7]`; intersecting over all `i`
gives all conflicting partners of `j` (including `j`). Clearing bits `<= j`
emits every unordered pair once, sorted lexicographically. Pure big-int
OR/AND/shift/bit_length arithmetic.

**Method B — direct cyclic-coordinate Chebyshev check
(`conflict_pairs_direct`, also `has_conflict_direct`).** Direct unordered-pair
loop: compute `diff = |p_i - q_i|` per coordinate and declare a conflict iff
every coordinate has `min(diff, 7 - diff) <= 1` (equivalently with `diff in
0..6`: `diff <= 1 or diff == 6`). No bitsets and no shared conflict predicate.

**Independence evidence:** the two predicates share no helper function; a test
monkeypatches `conflict_pairs_direct` to raise while calling
`conflict_pairs_bitmask` (and vice versa) and both still work; shared bytecode
`co_names` are only `append`, `len`, `range`. Fuzz/oracle checks agree
pair-for-pair on all 128 subsets of `Z_7`, 400 randomized mixed cases, and all
seed/mutation runs below.

## Edge cases and subtleties

- **`d = 1` maximum independent set is 3.** Exhaustive enumeration of all
  `2^7 = 128` subsets gives independence counts by size `{0:1, 1:7, 2:14, 3:7}`,
  so `alpha(C_7) = 3` and there are exactly seven independent 3-sets. All 35
  four-point subsets are rejected by both methods. No d=1 witness can beat the
  certified baseline (`3 < 3.2588...`). For context, the obstruction map lists
  `alpha(C_7^2)=10`, `alpha(C_7^3)=33` (not re-proved here).
- **Cyclic distance wraps:** differences `0, 1, 6` are conflicting; `2, 5` are
  distance 2 (safe); `3, 4` are distance 3. E.g. `(0,...,0)` vs `(6,...,6)`
  conflicts, `(0,...,0)` vs `(2,...,2)` does not. Coordinates `6` and `0` are
  valid and exercised in `d=1..16`.
- **Python `bool` is an `int` subclass:** every integer check uses
  `type(x) is int`, so JSON `true`/`false` are rejected in coordinates, `d`,
  and `claimed_M`.
- **JSON number forms:** `0.0`, `1.0`, `1e0`, `"0"` are rejected (`float` or
  `str`); JSON `-0` parses to integer `0` and is accepted; huge integer
  literals are parsed exactly then rejected by the `[0,6]` range (no overflow).
- **Duplicates:** explicit `duplicate.point` error plus both methods return the
  duplicate pair(s); triple duplicate yields all `C(3,2)=3` pairs. Duplicate
  plus `claimed_M` mismatch reports both error classes.
- **Empty witness:** `claimed_M=0, points=[]` is format-valid, vacuously
  zero-conflict, and has `bound.claimed_M_beats_certified_baseline=false`; it
  certifies no lower bound. `claimed_M` mismatch is always an error.
- **Determinism:** conflict pair lists are sorted `(j,k)` with `j<k`; no set
  iteration affects output; result JSON has fixed keys; repeated calls, permuted
  input key order, and two fresh CLI subprocesses give byte-identical canonical
  JSON. Test fixture canonical SHA-256 prefix: `c227507d3ad64474`.
- **d=1..16 coverage:** valid fixtures exist in every dimension (diagonal
  `{0,2,4}` set of size 3; deterministic `{0,2,4}^d` samples; an 81-point
  `{0,2,4}^4` code padded into d=4,5,8,16). An injected point at cyclic offset
  +1 in every coordinate is caught in every dimension.

## Seed agreement evidence (read-only inputs)

All five full seed files were parsed and verified with both methods; SHA-256
prefixes match `seeds/README.md` exactly. Every seed has zero conflicts under
both methods, complete pair lists equal (`[] == []`), and none beats the
certified baseline.

| seed | d | M | sha256 prefix | A pairs | B pairs | agree | A time | B time |
|---|---:|---:|---|---:|---:|---|---:|---:|
| `d4_M108.txt` | 4 | 108 | `fe438f33338f2401` | 0 | 0 | yes | 0.001s | 0.001s |
| `d5_M367.txt` | 5 | 367 | `d10f43a2b03eb020` | 0 | 0 | yes | 0.001s | 0.012s |
| `d6_M1118.txt` | 6 | 1118 | `44dc88356a469f9d` | 0 | 0 | yes | 0.002s | 0.192s |
| `d7_M3686.txt` | 7 | 3686 | `a03c223141d149a9` | 0 | 0 | yes | 0.027s | 2.823s |
| `d8_M12143.txt` | 8 | 12143 | `79e5decb5fe82755` | 0 | 0 | yes | 0.565s | 45.507s |

Total: **17,422** points, **0** conflicts in both methods, 5/5 agreement.
Method B is much slower on the dense d=8 seed (45.5 s vs 0.6 s for Method A);
Method A's point-index bitsets are the practical choice for large seeds.

Non-vacuous mutation agreement (10 cases, complete pair-list comparison):
append a duplicate of point 0 gives exactly `[[0, M_sub]]` for every seed;
append a point at `+1 mod 7` in every coordinate from point 0 gives conflict
pair counts `5, 8, 5, 15, 28` for d4..d8 (all include `[0, M_sub]`), with both
methods agreeing pair-for-pair in every case (66 conflict pairs total).
Mutations use the full seed for d4–d6 and the deterministic first 2000 points
for d7/d8 (`mutation_input_points` in the JSON); the unmodified seed is always
verified in full.

## Commands and pass/fail evidence

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w01

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  discrete_z7_verifier.py --selftest
# exit 0; SUMMARY 5/5 passed

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  test_discrete_z7_verifier.py > outputs/selftest_output.txt
# exit 0; SUMMARY 40/40 passed; stderr empty

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  measure_seeds.py > outputs/seed_agreement_output.txt
# exit 0; SUMMARY 21/21 checks passed; all_passed true

# Verify a candidate witness:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  discrete_z7_verifier.py --verify path/to/witness.json
# exit 0 iff ok (format + zero-conflict); canonical deterministic JSON output
```

Test coverage (40/40): exhaustive d=1 dual agreement and `alpha=3`; d=1..16
valid/injected fixtures; 81-point d=4..16 lift; wrap/boundary arithmetic;
duplicates; `claimed_M`; coordinate types/ranges/lengths/d-bounds; required
fields/kind/provenance; strict JSON (NaN/Infinity, duplicate keys, BOM,
trailing/malformed, floats/exponents/bools/strings, `-0`, huge ints);
seed-parser; predicate independence; 400-case randomized oracle agreement;
determinism; exact baseline thresholds for d=1..16; result schema; CLI exit
codes/byte-determinism/seed/invalid-UTF-8. No `__pycache__`, `.pyc`, or temp
files remain.

## Shared verifier audit (`checks/verify_lower_and_quantum.py`, read-only)

- Its `--selftest` passes **60/60** (`ok: true`, exit 0).
- Direct probe of its discrete functions: 500 randomized mixed cases (d=1..10)
  show **zero** disagreement between `conflict_bigint_bitmask`,
  `conflict_direct_cyclic`, and an independent oracle; all 5 full seeds are
  `ok=true, accepted=true` with `details.beats_certified_baseline=false`.
- **No soundness defect found** in the shared discrete conflict/validation
  logic. Concrete schema/semantic gaps versus the recommended strict rules:
  1. `schema.source` checks only `source.pod` and `source.agent`; a witness
     with missing/empty `source.method` is still `ok=true, accepted=true`
     (fixture `no_method`). Recommended: require non-empty `source.method`.
  2. Optional `notes` is not type-checked: `notes: 5` is accepted.
  3. `claimed_M=0, points=[]` is rejected by `schema.claimed_M` (`>= 1`),
     whereas the format is vacuously valid under a literal reading; document
     this as an intentional policy if desired (soundness unaffected).
  4. `accepted=true` / `status="verified"` means verified candidate, **not**
     baseline improvement: valid non-improving witnesses (e.g. d=1 M=3 and all
     five seeds) have `accepted=true` with
     `details.beats_certified_baseline=false`. Record claims must additionally
     require that flag (and `exact_bound_certificate`).

## Blockers / limits

None. Limits: full seed verification is exact for d=4..8; d=9..16 is covered
by valid sparse/lifted fixtures (up to 81 points), not dense enumerations. The
seed files are inputs only and not candidates.
