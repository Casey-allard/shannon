# lq-p5-w17 — Round-2 clean copy (d=4, M=108 seed kernel certificate)

**Round:** 2 (R2-7 cleanup)
**Agent:** `lq-p5-w17` (Pod 5)
**Primary file:** `lq-p5-w17.lean`
**Strict verifier result:** **`ok: true`** (`accepted: true`, `status: verified`,
116/116 checks passed, including `--rerun-lean` pinned Lean 4.32.2 replay).

## Round-2 note

- Source copied read-only from Round-1
  `runs/round1/pod5_lean/agents/lq-p5-w17/lq-p5-w17.lean`; sha256 identical
  (`5ec11c6be011bc4b97e0cd6137a3158003b7a1a88803581e19a920cfb95fdee1`).
- No `#eval`/`#eval!`/`#exit` or other forbidden token was present in the
  Round-1 primary; no cleanup removal was needed. Static scan: 0 hits.
- Imports: `Init`, `Init.Omega` only. Zero `sorry`/`admit`/`axiom` declarations,
  no trusted evaluation oracle. Theorem statements are unchanged from Round 1.
- Fresh Round-2 compile from this directory exit code **0**:
  `/usr/bin/time -p /opt/homebrew/bin/lean lq-p5-w17.lean`
  (`real 20.35 s`, `user 12.93 s`, `sys 0.55 s`; `exit_code.txt`, `time.log`).
- `compile.log` is the exact compile output (24 `#print axioms` lines, no
  errors/warnings); `axioms.log` is the exact extracted axiom lines.
- `lean_manifest.json` is strict v1.1.0 (`manifest_kind:"lean_module"`,
  `claim_id:"pod5r2-lq-p5-w17"`, 24 manifest declarations parsed from
  `compile.log`, sha256, `lean` block with version 4.32.2 / exit_code 0 /
  `log_path:"compile.log"` / replay command, and `axioms` mapping).
- Validated from campaign root with:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w17/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w17/verifier_result.json`
  → `ok: true`, `summary: {checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1}`.

## Task and mathematical content (unchanged from Round 1)

Kernel-certify the discrete `Z_7^4` seed witness of size 108 from
`seeds/d4_M108.txt` (sha256
`fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20`).
Independent exact integer Python check (`gen_data.py`, output
`verify_seed.log`): 108 rows, 5778 pairs, 0 conflicts.

Canonical definitions from `WORKER_BRIEF.md` §3 are in namespace `Pod5`:
`p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`, `Z7Point`,
`p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`. The 108 rows are stored
verbatim in `p5D4Raw : List (List Nat)` and converted to
`p5D4List : List (Z7Point 4)`.

The computable Bool checker `p5Z7PackingCheck` (with `p5Z7NearB`, `p5Z7OKB`)
is proved sound by `p5Z7PackingCheck_sound`; kernel `decide` proves
`p5D4Check_true : p5Z7PackingCheck 4 p5D4List = true`.

## Main theorems and axioms

| name | statement | axioms |
|---|---|---|
| `Pod5.p5D4Check_true` | `p5Z7PackingCheck 4 p5D4List = true` | `[propext]` |
| `Pod5.p5D4List_length` | `p5D4List.length = 108` | `[propext]` |
| `Pod5.p5D4List_packing` | `p5Z7Packing 4 p5D4List` | `[propext, Quot.sound]` |
| `Pod5.p5D4List_packing_and_length` | `p5Z7Packing 4 p5D4List ∧ p5D4List.length = 108` | `[propext, Quot.sound]` |
| `Pod5.p5SeedD4_packing` | `∃ S : List (Z7Point 4), p5Z7Packing 4 S ∧ S.length = 108` | `[propext, Quot.sound]` |
| `Pod5.p5Z7PackingCheck_sound` | `p5Z7PackingCheck d S = true → p5Z7Packing d S` | `[propext, Quot.sound]` |
| `Pod5.p5D4_thetaGe` | `ThetaGe 108 4` | `[propext, Classical.choice, Quot.sound]` |

All 24 exported declaration axiom lines are in `compile.log` / `axioms.log`
and the manifest `axioms` mapping; every axiom is inside the allowed
`{propext, Classical.choice, Quot.sound}`. Product/power stretch lemmas
(`p5Join_*`, `p5Z7Conflict_join`, `p5Prod_*`, `p5Pow_packing_generic`) are
unchanged. `ThetaGe 108 4` is a validation bound (`108^(1/4) ≈ 3.2237`), not
a new record and not a corridor move.

## Files

- `lq-p5-w17.lean` — primary compiled Lean file (clean).
- `compile.log`, `axioms.log`, `exit_code.txt`, `time.log`.
- `lean_manifest.json` — strict v1.1.0 manifest.
- `verifier_result.json`, `verifier_stdout.txt` — strict verifier output.
- `make_manifest.py` — regenerates the manifest using the v1.1.0 parser/static scan.
- `gen_data.py`, `d4_literal.txt`, `verify_seed.log` — exact seed check/data.
- `README.md`, `submission.json`.

## Blockers

None for Part A. Part B (`witness_d6/` intermediate-record prototype) was not
started as a Lean module before the Round-2 wrap-up order; see
`runs/round2/pod5_lean_round2/witness_d6/STATUS.md` for the honest status.
