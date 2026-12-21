# lq-p5-w05 — Round-2 clean copy (Part A)

**Agent:** `lq-p5-w05` (Pod 5, Round 2)
**Source:** copied unchanged from Round 1
`runs/round1/pod5_lean/agents/lq-p5-w05/lq-p5-w05.lean`
(sha256 `74a1c7d828cd728bfd661a20ee0568cf8cedb9f0032822ed9d29f23f253706dc`).

## Round-2 note

* The Round-1 primary contained no `#eval`/diagnostic lines and imports only
  `Init` and `Init.Omega`; no source cleanup was required. The Round-2 primary
  is byte-identical to the Round-1 primary and all theorem statements are
  unchanged.
* Fresh Round-2 compile from this directory:
  `/opt/homebrew/bin/lean lq-p5-w05.lean > compile.log 2>&1; echo $? > exit_code.txt`
  — exit code **0**, Lean 4.32.2, 10 `#print axioms` output lines.
* `axioms.log` = exact `#print axioms` lines from `compile.log`.
* `lean_manifest.json` regenerated with the strict v1.1.0 parser
  (`parse_print_axioms_report`, `lean_static_scan`, `lean_declarations_and_imports`
  from `checks/verify_lower_and_quantum.py`):
  `manifest_kind:"lean_module"`, `claim_id:"pod5r2-lq-p5-w05"`,
  declarations = the 10 sorted theorem names parsed from `compile.log`,
  axioms mapping covers all 10 declarations.
* Strict verification from campaign root with `--rerun-lean`:
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w05/lean_manifest.json --rerun-lean --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w05/verifier_result.json`
  — **ok: true**, result `status: verified`, summary
  `checked: 1, passed: 1, failed: 0, accepted_as_certificate: 1`
  (see `verifier_result.json`).

## Task and content (same as Round 1)

Converse embedding: every discrete `Z_7^d` packing is a resolution-`q` torus
packing via `k ↦ k*q` for every `q > 0`. Definitions `p5Cyc`, `TorusPoint`,
`p5TorusConflict`, `p5TorusPacking`, `Z7Point`, `p5Z7Conflict`, `p5Z7Packing`,
`ThetaGe`, `ThetaGeRat` are the canonical ones from `WORKER_BRIEF.md` §3.

**Forced signature note:** `p5ScaleZ7` carries `hq : 0 < q` because at `q = 0`
the codomain `TorusPoint 0 d = Fin d → Fin 0` is empty for `d > 0`; the total
successor-resolution variant `p5ScaleZ7Succ` is also provided. All theorems
below hold for every `q > 0`.

### Theorems (10 declarations in manifest/axioms.log)

* `Pod5.p5ScaleZ7_val` — `((p5ScaleZ7 q hq x) i).val = (x i).val * q` (no axioms)
* `Pod5.p5Cyc_mul_right` — `p5Cyc (7*q) (a*q) (b*q) = q * p5Cyc 7 a b` (`propext`)
* `Pod5.p5Cyc_scale_lt` — `p5Cyc 7 a b < 2 → p5Cyc (7*q) (a*q) (b*q) < 2*q` (`propext`)
* `Pod5.p5Cyc_scale_lt_iff` — threshold equivalence for `q > 0` (`propext`, `Classical.choice`, `Quot.sound`)
* `Pod5.p5ScaleZ7_inj` — `Function.Injective (p5ScaleZ7 q hq)` (`propext`, `Quot.sound`)
* `Pod5.p5Z7Conflict_imp_torusConflict` — discrete conflict embeds to torus conflict (`propext`)
* `Pod5.torusConflict_scale_imp_p5Z7Conflict` — reverse direction (`propext`, `Classical.choice`, `Quot.sound`)
* `Pod5.p5Z7Conflict_scale_iff` — conflict equivalence on scaled points (`propext`, `Classical.choice`, `Quot.sound`)
* `Pod5.p5Z7Packing_scale_torus` — `p5Z7Packing d S → p5TorusPacking q d (S.map (p5ScaleZ7 q hq)) ∧ length = S.length` (`propext`, `Classical.choice`, `Quot.sound`)
* `Pod5.p5Z7Packing_exists_torus_packing` — existence of same-length torus packing (`propext`, `Classical.choice`, `Quot.sound`)

No blockers. Proof/cleanup unaffected by Round 2: only Part A was performed per wrap-up order.
