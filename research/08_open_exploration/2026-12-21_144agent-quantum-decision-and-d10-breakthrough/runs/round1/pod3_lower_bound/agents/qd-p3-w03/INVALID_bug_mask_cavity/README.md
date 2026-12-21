# INVALID / RETRACTED artifacts — packed-bitset row/column mask bug

Everything in this subdirectory is **INVALID and RETRACTED**; none of it may be
used as a record, witness, or mathematical claim.

## The bug

The first version of `../cavity_check.py` (and `../cavity_improve.py`) built a
packed bitset `forbidden` of shape `(16807, 263)` uint64 (`263 = ceil(16807/64)`)
and then wrote

```python
forbidden[W - 1] &= mask_last       # WRONG: indexes ROW 262 (a coset), all columns
```

instead of the intended last-word column mask

```python
forbidden[:, W - 1] &= mask_last    # correct (and a no-op here, spare bits are 0)
```

The wrong line restricted every 64-bit word of **row 262** to its low 39 bits,
destroying most of the forbidden-neighbour bits of coset index 262. That made
coset 262 look like a "cavity" with 6550 single-point-addable points and led to
spurious greedy/LNS extensions M=135002 and M=135036 built from it.

## Evidence of invalidity

`verifier_rejected_M135036.json` is the pinned shared-verifier report
(`checks/verify_lower_and_quantum.py` v1.1.0) on the M=135036 extension:
top-level `ok=false`, summary `checked=1, passed=0, failed=1,
accepted_as_certificate=0`, with a failed independence check reporting conflict
pair `[46948, 134756]` (indices into the sorted witness list). The M=135002
subset is a subset of the same spurious cavity construction and fails for the
same reason (conflicting points in coset 262 vs the original witness).

## Corrected result (in the parent directory)

After fixing the mask to `forbidden[:, W - 1] &= mask_last` and rerunning:

- `../cavity_check.py` -> `../cavity_check.json`, `../cavity_check_stdout.txt`:
  total single-point-addable points = **0**; all 16807 first-layer cosets have
  `F_c = 0`; the valid M=134753 witness is **maximal under whole-coset
  single-point extension**.
- `../cavity_improve.py` -> `../cavity_improve.json`, `../cavity_improve_stdout.txt`:
  `F_262` is empty, so the cavity graph/LNS is not applicable; no extended
  witness is produced.

## Files here (all INVALID)

- `qd-p3-w03-d10-M135002-cavity-ext-v1.json` — retracted witness, do not use.
- `qd-p3-w03-d10-M135036-cavity-lns-v1.json` — retracted witness, verifier rejected.
- `cavity_improve_best_indices.json` — spurious cavity subset indices.
- `cavity_check_invalid.json`, `cavity_check_invalid_stdout.txt` — pre-fix output.
- `cavity_improve_invalid.json`, `cavity_improve_invalid_stdout.txt` — pre-fix output.
- `verifier_rejected_M135036.json`, `.stdout`, `.stderr` — pinned verifier rejection.
