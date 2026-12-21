# lq-p5-w20 — Round-2 clean copy (Part A)

**Agent:** `lq-p5-w20` (Pod 5, Round 2)
**Source:** copied unchanged from Round 1
`runs/round1/pod5_lean/agents/lq-p5-w20/lq-p5-w20.lean`
(sha256 `9bea4eb4ff79f731a56dfdb82689eed6b67f3e6b566cb730f07a4305fdf4f208`).

## Round-2 note

* The Round-1 primary contained **no** `#eval`/diagnostic lines and used only
  `Init` / `Init.Omega`, so no source cleanup was required; the Round-2 primary is
  byte-identical to the Round-1 primary and all theorem statements are unchanged.
* Fresh Round-2 compile from this directory:
  `/opt/homebrew/bin/lean lq-p5-w20.lean > compile.log 2>&1; echo $? > exit_code.txt`
  — exit code **0**, Lean 4.32.2, 21 `#print axioms` output lines, no warnings.
* `axioms.log` = the exact 21 `#print axioms` lines from `compile.log`.
* `lean_manifest.json` regenerated with the strict v1.1.0 parser
  (`parse_print_axioms_report`, `lean_static_scan`, `lean_declarations_and_imports`
  from `checks/verify_lower_and_quantum.py`):
  `manifest_kind:"lean_module"`, `claim_id:"pod5r2-lq-p5-w20"`,
  declarations = the 21 theorem names parsed from `compile.log`,
  axioms mapping covers all 21 declarations.
* Strict verification from campaign root with `--rerun-lean`:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w20/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w20/verifier_result.json`
  — result **ok: true**, status `verified`, summary
  `checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1` (see
  `verifier_result.json`).

## Theorems (unchanged from Round 1)

Headline:
* `Pod5.p5TorusCertificate_thetaGe` — raw `List (Fin d → Nat)` numerator torus
  certificate: `hq : 0 < q`, range `x i < 7*q`, `pts.Nodup`, and pairwise
  `∃ i, 2*q ≤ p5Cyc (7*q) (x i) (y i)` imply `ThetaGe pts.length d`.
* `Pod5.p5DiscreteCertificate_thetaGe` — `Z_7^d` packing certificate
  (`Z7Point d = Fin d → Fin 7`): `p5Z7Packing d pts → ThetaGe pts.length d`.
* `Pod5.p5DiscreteCertificate_thetaGe_of_sep` — explicit nodup +
  coordinatewise separation form of the discrete certificate.

Supporting exported theorems (21 total in `axioms.log` / manifest):
`p5Cyc_self`, `p5Cyc_lt_of_mod_left`, `p5Cyc_lt_of_mod_right`,
`p5Cyc7_lt_two_cases`, `p5Floor_lt_nat`, `p5Floor_lt`, `p5ProdPoint_fst`,
`p5ProdPoint_snd`, `p5List_sum_map_const`, `p5TensorList_length`,
`p5TensorList_mem`, `p5TensorList_nodup`, `p5TensorList_conflict_eq`,
`p5TensorPacking`, `p5ZeroPacking`, `p5PowList_length`, `p5PowList_packing`,
`p5FloorPoint_val`.

## Axioms

Every declared theorem depends only on a subset of
`{propext, Classical.choice, Quot.sound}`; `Pod5.p5Cyc7_lt_two_cases` depends on
no axioms. Exact per-theorem lists are in `lean_manifest.json` and `axioms.log`.

## Files

`lq-p5-w20.lean`, `compile.log`, `exit_code.txt`, `axioms.log`,
`lean_manifest.json`, `verifier_result.json`, `README.md`, `submission.json`.

## Blockers

None for Part A.
