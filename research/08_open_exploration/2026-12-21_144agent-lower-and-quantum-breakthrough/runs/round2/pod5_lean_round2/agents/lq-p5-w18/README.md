# lq-p5-w18 — Round 2 clean copy (R2-7, Part A)

## Source and cleanup

- Source copied read-only from Round 1:
  `runs/round1/pod5_lean/agents/lq-p5-w18/lq-p5-w18.lean`.
- The three actual `#eval` commands were removed from the primary
  `lq-p5-w18.lean` and moved verbatim to
  `diagnostics/eval_receipts.lean`, clearly labelled:
  **"Non-proof diagnostics; not part of the kernel-checked proof set."**
  That diagnostics file is intentionally NOT listed in `lean_manifest.json`.
  Comments mentioning `#eval` remain comments only (the v1.1 static scanner
  strips comments/strings first).
- Proof bodies, theorem statements and witness data are unchanged from
  Round 1. No `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`/`partial`.
- Honest mathematical state unchanged: **only the 100-point subset packing
  `p5SeedD5Sub_packing` is claimed/proved.** The full 367-point `decide`
  theorem is NOT proved and NOT claimed. The moved `#eval` lines were
  non-proof diagnostics only.

## Hierarchy

- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
  (`claim_id: pod5r2-lq-p5-w18`; single file `lq-p5-w18.lean`; 10 declared
  names/axioms parsed strictly from `compile.log`).
- `compile.log`, `exit_code.txt` — fresh Round-2 compile output and exit code.
- `axioms.log` — exact `#print axioms` lines from `compile.log`.
- `diagnostics/eval_receipts.lean` — moved non-proof `#eval` diagnostics.
- `verifier_result.json`, `verifier_stdout.txt` — strict verifier run.
- `submission.json` — Round-2 submission metadata.

## Fresh compile

Command (from this directory):

```
/opt/homebrew/bin/lean lq-p5-w18.lean > compile.log 2>&1
echo $? > exit_code.txt
```

Result: **exit code 0**, Lean 4.32.2, compile log contains only the ten
`#print axioms` result lines (plus harmless timing recorded separately in
`compile.time`: `real 10.52`, `user 7.89`, `sys 0.38`). No `#eval` output in
the primary log. The primary is `#eval`-free even in comments (`grep -c
"#eval" lq-p5-w18.lean` = 0).

## Theorems and axioms (unchanged)

Kernel-certified subset statement:

```lean
theorem Pod5.p5SeedD5Sub_check : p5CheckList p5SeedD5Sub = true := by decide
theorem Pod5.p5SeedD5Sub_length : p5SeedD5Sub.length = 100 := rfl
theorem Pod5.p5SeedD5Sub_packing :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = 100
```

Supporting/checker declarations printed in `compile.log`:
`Pod5.p5Cyc7_symm`, `Pod5.p5Cyc7_self`, `Pod5.p5ConfNat_iff_fin`,
`Pod5.p5Z7ConflictB_iff`, `Pod5.p5Z7Conflict_symm`,
`Pod5.p5Z7ConflictB_self`, `Pod5.p5CheckList_sound`.

Axioms (see `axioms.log`): every declaration depends only on a subset of
`{propext, Quot.sound}`; four (`p5Cyc7_symm`, `p5Cyc7_self`,
`p5ConfNat_iff_fin`, `p5Z7Conflict_symm`) and `p5SeedD5Sub_length` depend on
no axioms. No `Classical.choice`, `sorryAx`, or `Lean.ofReduceBool`.

## Strict v1.1.0 verifier summary

Command from campaign root:

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w18/lean_manifest.json \
  --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w18/verifier_result.json
```

Result: `version 1.1.0`, `ok: true`, `status: verified`,
`summary: {"checked":1,"passed":1,"failed":0,"accepted_as_certificate":1}`.
Static scan hits: **zero** (`lean_static_scan` returns `[]`; imports are
`Init`, `Init.Omega` only). Replay with pinned Lean 4.32.2 passed, all
manifest declarations were printed by `#print axioms`, and captured/claimed
axioms matched replay.

## Blockers / scope

- Full 367-point seed `p5SeedD5_packing` remains **not proved** (kernel
  `decide` cost blocker from Round 1; no false claim made).
- Round-2 Part B (`witness_d6` prefix-pruned checker for d6 M1119/M1120) was
  not formalized as a new Lean module due the lead's wrap-up order to stop
  launching new Lean modules; only the planning/prefix-pair-count measurement
  is recorded under `runs/round2/pod5_lean_round2/witness_d6/`.
