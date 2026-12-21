# Pod 5 Round 2 — `lq-p5-w06` (`scale_grid` clean copy)

## Round-2 note

This directory is the clean Round-2 copy of the Round-1 `lq-p5-w06`
grid-refinement formalization. The Round-1 primary source was copied
read-only and is unchanged. It contains no `#eval` diagnostics, so no cleanup
removal was needed. The theorem statements are identical to Round 1.

- Round-1 source: `runs/round1/pod5_lean/agents/lq-p5-w06/lq-p5-w06.lean`
- Round-2 primary: `lq-p5-w06.lean`
- Primary sha256: `00b12f6e6650180c741df8b9d8b131a6170ed26cb2c913981e7456539b1133f7`
- Imports: `Init`, `Init.Omega` only.

## Files

- `lq-p5-w06.lean` — self-contained Lean 4.32.2 source.
- `compile.log` — exact stdout+stderr of the fresh Round-2 compile.
- `exit_code.txt` — `0`.
- `axioms.log` — exact `#print axioms` lines.
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest.
- `verifier_result.json` — strict verifier JSON receipt (`ok: true`).
- `verifier_stdout.txt` — captured strict verifier stdout.
- `submission.json` — machine-readable Round-2 submission.
- `README.md` — this file.

## Definitions and theorem statements

The canonical definitions from `WORKER_BRIEF.md` §3 are included unchanged:
`Pod5.p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`,
`Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`.

`p5ScaleTorus` is defined with the unavoidable positivity proof:

```lean
def Pod5.p5ScaleTorus (q d r : Nat) (hr : 0 < r)
    (x : TorusPoint q d) : TorusPoint (q * r) d :=
  fun i =>
    ⟨(x i).val * r, by
      have hlt : (x i).val * r < (7 * q) * r :=
        Nat.mul_lt_mul_of_pos_right (x i).isLt hr
      simpa [Nat.mul_assoc] using hlt⟩
```

Exported theorems:

```lean
theorem Pod5.p5Cyc_mul (n r : Nat) (_hn : 0 < n) (_hr : 0 < r)
    (a b : Fin n) :
    p5Cyc (n * r) (a.val * r) (b.val * r)
      = r * p5Cyc n a.val b.val

@[simp] theorem Pod5.p5ScaleTorus_val (q d r : Nat) (hr : 0 < r)
    (x : TorusPoint q d) (i : Fin d) :
    ((p5ScaleTorus q d r hr x) i).val = (x i).val * r

theorem Pod5.p5ScaleTorus_inj (q d r : Nat) (hr : 0 < r) :
    Function.Injective (p5ScaleTorus q d r hr)

theorem Pod5.p5TorusConflict_scale_iff (q d r : Nat) (hr : 0 < r)
    (x y : TorusPoint q d) :
    p5TorusConflict (q * r) d
        (p5ScaleTorus q d r hr x) (p5ScaleTorus q d r hr y)
      ↔ p5TorusConflict q d x y

theorem Pod5.p5TorusPacking_scale_grid
    {q d r : Nat} {S : List (TorusPoint q d)}
    (hr : 0 < r) (h : p5TorusPacking q d S) :
    p5TorusPacking (q * r) d (S.map (p5ScaleTorus q d r hr)) ∧
      (S.map (p5ScaleTorus q d r hr)).length = S.length

theorem Pod5.p5TorusPacking_scale_grid_exists
    {q d : Nat} {S : List (TorusPoint q d)}
    (h : p5TorusPacking q d S) :
    ∀ r : Nat, 0 < r →
      ∃ T : List (TorusPoint (q * r) d),
        p5TorusPacking (q * r) d T ∧ T.length = S.length
```

## Proof summary

- `p5Cyc_mul` pulls the positive factor `r` through the oriented cyclic
  difference, out of the modulus (`Nat.mul_mod_mul_right`), out of `n - d`
  (`Nat.sub_mul`), and out of `min` (`Nat.mul_min_mul_right`).
- `p5ScaleTorus_inj` cancels `r > 0` via `Nat.mul_right_cancel`.
- `p5TorusConflict_scale_iff` proves scaled conflict iff original conflict,
  with the degenerate `q = 0` case discharged from `Fin 0` inhabitance.
- `p5TorusPacking_scale_grid` combines injectivity, conflict reflection, and
  `List.length_map`; `p5TorusPacking_scale_grid_exists` is its existence
  corollary.

## Fresh Round-2 compile

```sh
cd runs/round2/pod5_lean_round2/agents/lq-p5-w06
/opt/homebrew/bin/lean lq-p5-w06.lean > compile.log 2>&1
echo $? > exit_code.txt
```

Lean version: 4.32.2 (commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`).
Exit code: **0**; compile log has no errors or warnings.

## Strict verifier result

Executed from the campaign root:

```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w06/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w06/verifier_result.json
```

- Tool version: `verify_lower_and_quantum.py` v1.1.0.
- Verifier exit code: **0**.
- Summary: `ok: true`, `checked: 1`, `passed: 1`, `failed: 0`,
  `accepted_as_certificate: 1`.
- Result status: `verified`; 44/44 manifest checks passed.
- Fresh pinned Lean 4.32.2 replay passed (`--rerun-lean`), static scan clean,
  Init-only imports, all declarations introduced by source, captured axioms
  match replay.

## Axioms (manually sorted as emitted by the parser)

| Theorem | Axioms |
|---|---|
| `Pod5.p5Cyc_mul` | `[propext]` |
| `Pod5.p5ScaleTorus_val` | `[propext]` |
| `Pod5.p5ScaleTorus_inj` | `[Quot.sound, propext]` |
| `Pod5.p5TorusConflict_scale_iff` | `[Classical.choice, Quot.sound, propext]` |
| `Pod5.p5TorusPacking_scale_grid` | `[Classical.choice, Quot.sound, propext]` |
| `Pod5.p5TorusPacking_scale_grid_exists` | `[Classical.choice, Quot.sound, propext]` |

All axioms are within `{propext, Classical.choice, Quot.sound}`. No `sorry`,
`admit`, declared `axiom`, `unsafe`, `partial`, `native_decide`, or `#eval`
is present. No blockers.
