# lq-p5-w02 — Round-2 clean copy (`torus_defs`, Pod 5)

## Round-2 status

- Source: `lq-p5-w02.lean` copied byte-identically from the Round-1 primary
  `runs/round1/pod5_lean/agents/lq-p5-w02/lq-p5-w02.lean`
  (sha256 `4a64a108c96fb07c2b123c3808cef7d482a95af14cda33964c4325dea6d20cf8`).
- Cleanup applied: **none needed** — the Round-1 source contains no `#eval`,
  `#exit`, `#guard_msgs`, or other forbidden tokens/imports. Definitions and
  all theorem statements/proofs are unchanged from Round 1.
- Fresh Round-2 compile from this directory:
  `cd <this dir> && /opt/homebrew/bin/lean lq-p5-w02.lean > compile.log 2>&1; echo $? > exit_code.txt`
  → **exit code 0**, log contains only the 17 `#print axioms` lines (no errors,
  no warnings, no `sorry`).
- Strict v1.1.0 manifest: `lean_manifest.json`
  (`claim_id: pod5r2-lq-p5-w02`, `manifest_kind: lean_module`, Init-only).
- Strict validation from campaign root (with `--rerun-lean`):
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w02/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w02/verifier_result.json`
  → **exit 0, `ok: true`, `accepted: true`, `status: verified`**,
  summary `checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1`,
  88/88 checks passed, pinned Lean 4.32.2 replay matched all 17 declarations.
- Axioms: only `propext` and `Quot.sound` (both allowed); no
  `Classical.choice`, no `sorryAx`, no `Lean.ofReduceBool`.
- Blockers: none. Round-1 optional floor-map / `p5TorusPacking_length` still
  not claimed.

## Files (Round 2)

- `lq-p5-w02.lean` — definitions and 17 exported theorems.
- `compile.log`, `exit_code.txt`, `axioms.log` — fresh compile receipts.
- `lean_manifest.json` — strict v1.1.0 Lean manifest.
- `verifier_result.json` — strict shared-verifier output (`ok: true`).
- `README.md`, `submission.json` — this report and machine summary.

## Definitions (namespace `Pod5`, unchanged from Round 1)

`p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`, `Z7Point`,
`p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`, plus helper
`p5Z7PointZero`.

## Theorems (17, all kernel-checked)

- `Pod5.p5TorusPacking_one_iff : p5TorusPacking 1 d S ↔ p5Z7Packing d S`
  (axioms: none).
- `Pod5.p5Z7Packing_pairwise :
  p5Z7Packing d S ↔ S.Nodup ∧
    List.Pairwise (fun x y => ¬ p5Z7Conflict d x y) S`
  (axioms: `Quot.sound`, `propext`).
- Constructors / sublists (axioms `Quot.sound`, `propext`):
  `Pod5.p5Z7Packing_nil`, `Pod5.p5Z7Packing_singleton`,
  `Pod5.p5Z7Packing_sublist`, `Pod5.p5Z7Packing_take`,
  `Pod5.p5Z7Packing_drop`, `Pod5.p5TorusPacking_nil`,
  `Pod5.p5TorusPacking_singleton`.
- Cyclic distance / conflict basics:
  `Pod5.p5Cyc_self` (`propext`),
  `Pod5.p5Cyc_symm` (`Quot.sound`, `propext`),
  `Pod5.p5Z7Conflict_self` (`propext`),
  `Pod5.p5Z7Conflict_symm` (`Quot.sound`, `propext`),
  `Pod5.p5Pairwise_rel_of_mem_ne` (`propext`).
- Zero-dimensional degeneration:
  `Pod5.p5Z7Point_zero_eq` (`Quot.sound`),
  `Pod5.p5Z7Point_zero_nodup_length_le_one` (`Quot.sound`, `propext`),
  `Pod5.p5ThetaGe_zero : ThetaGe M 0 ↔ M ≤ 1`
  (`Quot.sound`, `propext`).

Exact `#print axioms` lines are in `compile.log` / `axioms.log`, and the
manifest/verifier result records the same per-declaration axiom sets. No
imports beyond `Init` and `Init.Omega`; zero `sorry`/`admit`/`axiom`/
`native_decide`/`unsafe`/`partial`.
