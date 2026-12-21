# lq-p5-w07 — Round 2 (`prod_append`): coordinate concatenation for strong-product Cartesian products

**Round:** 2 (task R2-7 / Part A clean copy)
**Agent:** `lq-p5-w07` (Pod 5)
**Primary file:** `lq-p5-w07.lean`
**Status:** proved (Lean); strict v1.1.0 verifier `ok: true`
**Lean:** 4.32.2 (`/opt/homebrew/bin/lean`, pinned toolchain sha256 `1b370cfc…576554`)
**Imports:** `Init`, `Init.Omega` (core Init only)

## Round-2 note

`lq-p5-w07.lean` is a byte-identical, read-only copy of the Round-1 primary at
`runs/round1/pod5_lean/agents/lq-p5-w07/lq-p5-w07.lean` (sha256
`566b814be48c73b9e626415b234aa7f23d9483dbff07b50719cb5c8e299786b4`).
The Round-1 file contained no `#eval` receipts and no forbidden tokens, so no
source cleanup or statement changes were needed; all theorem statements are
unchanged. Round-2 artifacts were compiled fresh from this directory.

## Content

The file copies the canonical Pod-5 vocabulary (`p5Cyc`, `Z7Point`,
`p5Z7Conflict`, `p5Z7Packing`, `TorusPoint`, `p5TorusConflict`,
`p5TorusPacking`, `ThetaGe`, `ThetaGeRat`) into `namespace Pod5` and defines
the coordinate concatenation (for arbitrary `α : Type`):

```lean
def p5Cat {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) :
    Fin (d1 + d2) → α :=
  fun i => Fin.addCases (motive := fun _ => α) (fun j => x j) (fun j => y j) i
```

## Export list (6 theorems, sorted manifest names)

Every theorem depends only on `[Quot.sound, propext]` (no `Classical.choice`).

```lean
theorem p5Cat_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d1) :
    p5Cat x y (Fin.castAdd d2 j) = x j

theorem p5Cat_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d2) :
    p5Cat x y (Fin.natAdd d1 j) = y j

theorem p5Cat_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
    (h : p5Cat x y = p5Cat x' y') : x = x' ∧ y = y'

theorem p5Cat_eq_iff {α : Type} {d1 d2 : Nat} (x x' : Fin d1 → α) (y y' : Fin d2 → α) :
    p5Cat x y = p5Cat x' y' ↔ x = x' ∧ y = y'

theorem p5Z7Conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y'

theorem p5TorusConflict_cat_iff (q d1 d2 : Nat)
    (x x' : TorusPoint q d1) (y y' : TorusPoint q d2) :
    p5TorusConflict q (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5TorusConflict q d1 x x' ∧ p5TorusConflict q d2 y y'
```

Proofs: `p5Cat_left` / `p5Cat_right` by `simp [p5Cat]` using the core
`Fin.addCases_left` / `Fin.addCases_right` lemmas; `p5Cat_inj` by function
extensionality and `congrFun h` at `Fin.castAdd d2 j` / `Fin.natAdd d1 j`;
`p5Cat_eq_iff` is the converse wrapper; both conflict splits use the same
left/right projections forward and `Fin.addCases` on the coordinate `i`
backward.

## Round-2 compilation and strict verification

Fresh compile from the Round-2 agent directory:

```sh
/opt/homebrew/bin/lean lq-p5-w07.lean > compile.log 2>&1; echo $? > exit_code.txt
```

Exit code `0` (`exit_code.txt`); `compile.log` contains only the six
`#print axioms` lines and `axioms.log` is their exact copy:

```
'Pod5.p5Cat_left' depends on axioms: [propext, Quot.sound]
'Pod5.p5Cat_right' depends on axioms: [propext, Quot.sound]
'Pod5.p5Cat_inj' depends on axioms: [propext, Quot.sound]
'Pod5.p5Cat_eq_iff' depends on axioms: [propext, Quot.sound]
'Pod5.p5Z7Conflict_cat_iff' depends on axioms: [propext, Quot.sound]
'Pod5.p5TorusConflict_cat_iff' depends on axioms: [propext, Quot.sound]
```

Strict manifest: `lean_manifest.json` (`manifest_kind: "lean_module"`,
`claim_id: "pod5r2-lq-p5-w07"`, 6 sorted declarations, axioms mapping covers
all 6). Validation from campaign root:

```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w07/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w07/verifier_result.json
```

Result (verifier v1.1.0, exit code `0`): **`ok: true`**, result status
`verified`, `44/44` checks passed, summary
`{"accepted_as_certificate": 1, "checked": 1, "failed": 0, "passed": 1}`.
Pinned Lean 4.32.2 replay parsed all six declarations and matched the captured
axioms. Full per-check evidence is in `verifier_result.json`.

SHA-256:

- `lq-p5-w07.lean`: `566b814be48c73b9e626415b234aa7f23d9483dbff07b50719cb5c8e299786b4`
- `lean_manifest.json`: see file; `axioms.log` = `compile.log` content.

## Files

- `lq-p5-w07.lean` — primary Lean source (unchanged copy of Round 1).
- `compile.log` — exact stdout+stderr of the fresh Round-2 compile.
- `axioms.log` — exact `#print axioms` lines for all six theorems.
- `exit_code.txt` — compile exit status (`0`).
- `lean_manifest.json` — strict v1.1.0 Lean module manifest.
- `verifier_result.json` — strict verifier output (`ok: true`, `--rerun-lean`).
- `README.md` — this file.
- `submission.json` — Round-2 submission record.

## Blockers

None.
