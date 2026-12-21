# lq-p5-w11 — Round-2 clean copy (`pod5_lean_round2`)

## Round-2 note

- Source copied read-only from Round 1:
  `runs/round1/pod5_lean/agents/lq-p5-w11/lq-p5-w11.lean`.
- Cleanup applied: **none needed** — the Round-1 primary contains no `#eval`
  or other diagnostics; no `#eval` lines were present to move to
  `diagnostics/eval_receipts.lean`.
- The primary source is unchanged and proves the same theorem statements as
  Round 1 (master torus/discrete blow-up theorem and rational forms).
- Imports are `Init` and `Init.Omega` only. No `sorry`/`admit`/`axiom`/
  `native_decide`/`unsafe`/`partial` tokens occur outside comments/strings.

## Theorem statements (unchanged from Round 1)

- `Pod5.p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q)
  {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :
  ThetaGe S.length d`
- `Pod5.p5Master_z7_to_thetaGe {d : Nat} {S : List (Z7Point d)}
  (hS : p5Z7Packing d S) : ThetaGe S.length d`
- `Pod5.p5Master_torus_to_thetaGeRat {q d a b : Nat} (hq : 0 < q)
  (hb : 0 < b) {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S)
  (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d`
- `Pod5.p5Master_z7_to_thetaGeRat {d a b : Nat} (hb : 0 < b)
  {S : List (Z7Point d)} (hS : p5Z7Packing d S)
  (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d`

Supporting theorems (also unchanged): `p5Cyc_self`, `p5Cyc_of_le`,
`p5Cyc_of_ge`, `p5Cyc_floor_abstract`, `p5Cyc_floor_lemma`,
`floorMap_inj_on`, `torus_to_z7_packing`, `z7Prod_fst`, `z7Prod_snd`,
`z7ProdList_length`, `z7ProdList_nodup`, `z7ProdList_noconflict`,
`z7ProdList_packing`, `z7_to_thetaGe`, `thetaGe_to_rat`.

## Round-2 compile and strict validation

Compiled fresh from this directory:

```bash
/opt/homebrew/bin/lean lq-p5-w11.lean > compile.log 2>&1
echo $? > exit_code.txt
```

Result: exit code **0**, `compile.log` consists of 19 `#print axioms` lines
and is byte-identical to `axioms.log` (no warnings/errors).  Axioms are subsets
of `{propext, Classical.choice, Quot.sound}`:

- `[propext]`: `thetaGe_to_rat`;
- `[propext, Quot.sound]`: `p5Cyc_self`, `p5Cyc_of_le`, `p5Cyc_of_ge`,
  `z7Prod_fst`, `z7Prod_snd`, `z7ProdList_length`, `z7ProdList_nodup`;
- `[propext, Classical.choice, Quot.sound]`: all other theorems, including the
  four headline theorems.

Strict v1.1.0 manifest validation was run from the campaign root with
`--rerun-lean`:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w11/lean_manifest.json \
  --rerun-lean --json-out \
  runs/round2/pod5_lean_round2/agents/lq-p5-w11/verifier_result.json
```

Result: `ok: true`, `status: verified`, summary
`{"checked": 1, "passed": 1, "failed": 0, "accepted_as_certificate": 1}`.
The manifest declares 19 theorem names parsed from `compile.log` by the v1.1
parser; all are introduced by the source and match the replayed axiom mapping.

## Files

- `lq-p5-w11.lean` — clean Round-2 primary (identical source to Round 1).
- `compile.log`, `axioms.log`, `exit_code.txt` — fresh Round-2 artifacts.
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest.
- `verifier_result.json` — full strict verifier receipt (`ok: true`).
- `README.md`, `submission.json` — this summary and machine-readable claim.
