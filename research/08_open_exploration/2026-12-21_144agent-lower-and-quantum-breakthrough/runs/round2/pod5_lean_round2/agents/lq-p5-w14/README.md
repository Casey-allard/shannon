# lq-p5-w14 — Round 2 clean copy (R2-7)

Round-2 cleanup copy of the Round-1 module (R2-7). The primary Lean source is the Round-1 `lq-p5-w14.lean` with all 8 `#eval` commands and their section header removed; the lines were moved verbatim to `diagnostics/eval_receipts.lean` (clearly marked NON-PROOF DIAGNOSTICS, not manifest-listed and not part of the kernel-checked proof set). `compile.log`/`axioms.log`/`exit_code.txt` and the strict v1.1.0 `lean_manifest.json` were regenerated from the clean primary. No theorem statement or proof changed. Strict verifier v1.1.0 `--rerun-lean` result: `ok: true` (76/76 checks, `accepted_as_certificate: 1`, 0 failed).

---

# lq-p5-w14 — `z7_checker`: computable Bool verifier for discrete `Z_7^d` witnesses

- **Agent:** `lq-p5-w14` (Pod 5, `pod5_lean`, campaign 2026-12-21)
- **Task:** `z7_checker`
- **Primary file:** `lq-p5-w14.lean` (Lean 4.32.2, `import Init`, `import Init.Omega` only)
- **Status:** `proved (Lean)` — kernel checked, compile **exit code 0**
- **SHA-256 of `lq-p5-w14.lean`:**
  `aab7ab7cce0573e45b76430ffe0e184d1d5d0a49ac2a69b094e631e92130caec`

## Deliverables in this directory

| file | contents |
|---|---|
| `lq-p5-w14.lean` | definitions, total Bool verifier, all proofs, `#print axioms` (no `#eval` commands) |
| `compile.log` | exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w14.lean` (only the 14 `#print axioms` lines) |
| `diagnostics/eval_receipts.lean` | NON-PROOF diagnostics; the 8 Round-1 `#eval` lines moved verbatim; not manifest-listed |
| `lean_manifest.json` | strict v1.1.0 lean_module manifest (`claim_id: pod5r2-lq-p5-w14`) |
| `verifier_result.json`, `verifier_stdout.txt` | `checks/verify_lower_and_quantum.py --manifest ... --rerun-lean` result (`ok: true`) |
| `axioms.log` | the `#print axioms` lines extracted from `compile.log` |
| `exit_code.txt` | `EXIT=0` |
| `README.md` | this file |
| `submission.json` | machine-readable submission |

Reproduce from this directory:

```sh
/opt/homebrew/bin/lean lq-p5-w14.lean > compile.log 2>&1; echo $?
# -> 0
```

## Canonical definitions (WORKER_BRIEF §3)

```lean
def p5Cyc (n a b : Nat) : Nat :=
  let d := (a + n - b) % n
  min d (n - d)

def TorusPoint (q d : Nat) := Fin d → Fin (7 * q)
def p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q
def p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y

def Z7Point (d : Nat) := Fin d → Fin 7
def p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2
def p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y

def ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k
def ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length
```

All of these are reproduced verbatim in the namespace `Pod5`.

## Verifier definitions

```lean
/-- A row is valid for dimension d iff it has length d and all entries are < 7. -/
def p5RowValid (d : Nat) (row : List Nat) : Bool :=
  decide (row.length = d) && row.all (fun x => decide (x < 7))

/-- Total conversion row -> Z7Point d. Out-of-range entries are reduced mod 7
and missing entries default to 0; p5RowValid is checked separately, so on
valid rows this is the identity coordinate map. -/
def p5RowToPoint (d : Nat) (row : List Nat) : Z7Point d :=
  fun i => ⟨(row.getD i.val 0) % 7, Nat.mod_lt (row.getD i.val 0) (by decide : 0 < 7)⟩

def p5PointEqB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all (fun i => decide (x i = y i))

def p5Z7ConflictB (d : Nat) (x y : Z7Point d) : Bool :=
  (List.finRange d).all (fun i => decide (p5Cyc 7 (x i).val (y i).val < 2))

def p5AllDistinctB (d : Nat) : List (Z7Point d) → Bool
  | [] => true
  | x :: xs => (! xs.any (fun y => p5PointEqB d x y)) && p5AllDistinctB d xs

def p5PairOKB (d : Nat) (x y : Z7Point d) : Bool :=
  p5PointEqB d x y || ! p5Z7ConflictB d x y

def p5AllPairOKB (d : Nat) (S : List (Z7Point d)) : Bool :=
  S.all (fun x => S.all (fun y => p5PairOKB d x y))

/-- Total Bool verifier for discrete Z_7^d witnesses given as rows of Nat. -/
def p5CheckZ7 (d : Nat) (pts : List (List Nat)) : Bool :=
  pts.all (p5RowValid d) &&
  p5AllDistinctB d (pts.map (p5RowToPoint d)) &&
  p5AllPairOKB d (pts.map (p5RowToPoint d))
```

`p5CheckZ7` is total and computable (structural recursion / `List.all`,
`List.any`, `Nat` division). It returns `true` only when all rows are valid,
the mapped points are pairwise distinct, and every ordered pair is either
equal or has a coordinate with `p5Cyc 7 x_i y_i ≥ 2`.

## Main theorem statements

```lean
/-- Soundness: accepted input yields an explicit list of Z7Points of the same
length that is a p5Z7Packing. Witness S = pts.map (p5RowToPoint d). -/
theorem p5CheckZ7_sound (d : Nat) (pts : List (List Nat))
    (h : p5CheckZ7 d pts = true) :
    ∃ S : List (Z7Point d), p5Z7Packing d S ∧ S.length = pts.length
```

```lean
/-- Explicit verifier specification: acceptance implies (1) every row has
length d, (2) every entry is < 7, (3) the converted points are pairwise
distinct, (4) every pair of distinct converted points has a coordinate with
cyclic distance ≥ 2 in Z_7. -/
theorem p5CheckZ7_spec (d : Nat) (pts : List (List Nat))
    (h : p5CheckZ7 d pts = true) :
    (∀ row ∈ pts, row.length = d) ∧
    (∀ row ∈ pts, ∀ v ∈ row, v < 7) ∧
    (pts.map (p5RowToPoint d)).Nodup ∧
    (∀ x ∈ pts.map (p5RowToPoint d), ∀ y ∈ pts.map (p5RowToPoint d), x ≠ y →
      ∃ i : Fin d, 2 ≤ p5Cyc 7 (x i).val (y i).val)
```

```lean
/-- Completeness on canonically encoded point lists. -/
theorem p5CheckZ7_complete (d : Nat) (S : List (Z7Point d))
    (h : p5Z7Packing d S) : p5CheckZ7 d (p5EncodeList d S) = true
```
where
```lean
def p5EncodePoint (d : Nat) (x : Z7Point d) : List Nat :=
  (List.finRange d).map (fun i => (x i).val)
def p5EncodeList (d : Nat) (S : List (Z7Point d)) : List (List Nat) :=
  S.map (p5EncodePoint d)
```

### Supporting exported theorems

| theorem | statement (informal) | axioms |
|---|---|---|
| `Pod5.p5PointEqB_true_iff` | `p5PointEqB d x y = true ↔ x = y` | `propext, Quot.sound` |
| `Pod5.p5Z7ConflictB_true_iff` | `p5Z7ConflictB d x y = true ↔ p5Z7Conflict d x y` | `propext, Quot.sound` |
| `Pod5.p5Z7ConflictB_false_sound` | `p5Z7ConflictB d x y = false → ¬ p5Z7Conflict d x y` | `propext, Quot.sound` |
| `Pod5.p5AllDistinctB_sound` | `p5AllDistinctB d S = true → S.Nodup` | `propext, Quot.sound` |
| `Pod5.p5AllDistinctB_complete` | `S.Nodup → p5AllDistinctB d S = true` | `propext, Quot.sound` |
| `Pod5.p5RowValid_length` | `p5RowValid d row = true → row.length = d` | `propext` |
| `Pod5.p5RowValid_bound` | `p5RowValid d row = true → row.all (·<7) = true` | `propext` |
| `Pod5.p5RowToPoint_val_of_valid` | valid row: `(p5RowToPoint d row i).val = row.get ⟨i.val, _⟩` | `propext, Quot.sound` |
| `Pod5.p5RowToPoint_encodePoint` | `p5RowToPoint d (p5EncodePoint d x) = x` | `propext, Quot.sound` |
| `Pod5.p5RowValid_encodePoint` | `p5RowValid d (p5EncodePoint d x) = true` | `propext, Quot.sound` |
| `Pod5.p5CheckZ7_rows_valid` | `p5CheckZ7 d pts = true → pts.all (p5RowValid d) = true` | `propext` |
| `Pod5.p5CheckZ7_sound` | main soundness theorem above | `propext, Quot.sound` |
| `Pod5.p5CheckZ7_spec` | explicit four-condition specification above | `propext, Classical.choice, Quot.sound` |
| `Pod5.p5CheckZ7_complete` | completeness for canonical encodings | `propext, Classical.choice, Quot.sound` |

Every theorem's axiom set is a subset of
`{propext, Classical.choice, Quot.sound}`. No `sorryAx` and no extra axioms
appear in `axioms.log`.

## Proof idea

- **Bool reflection.** `List.all_eq_true` (`l.all p = true ↔ ∀ x ∈ l, p x = true`),
  `List.any_eq_true`, `List.all_eq_false`, `Bool.and_eq_true`,
  `Bool.or_eq_true` and `decide_eq_true`/`of_decide_eq_true` turn the Bool
  checks into `Prop`-level facts. `List.finRange` + `List.mem_finRange`
  enumerate the coordinates of `Fin d`.
- **Point equality.** `p5PointEqB_true_iff` follows from coordinatewise
  equality + `funext` (hence `propext`, `Quot.sound`).
- **Conflict test.** `p5Z7ConflictB_true_iff` is the `List.all_eq_true`
  reflection of `p5Z7Conflict`; `p5Z7ConflictB_false_sound` is its contrapositive.
- **Distinctness.** `p5AllDistinctB_sound` is induction on the list using
  `List.nodup_cons` and `List.any_eq_true`; `p5AllDistinctB_complete` is the
  converse induction with `exfalso` when `any` would witness a duplicate.
- **Soundness.** Decompose `p5CheckZ7 d pts = true` into
  `rows ∧ distinct ∧ pairOK`. Take `S := pts.map (p5RowToPoint d)`.
  `S.length = pts.length` is `List.length_map`. `Nodup` is
  `p5AllDistinctB_sound`. For `x ∈ S, y ∈ S, x ≠ y`, `p5AllPairOKB` gives
  `p5PointEqB d x y = true ∨ ¬(p5Z7ConflictB d x y = true)`; the first case
  contradicts `x ≠ y` by `p5PointEqB_true_iff`, the second yields
  `¬ p5Z7Conflict d x y` by `p5Z7ConflictB_false_sound`.
- **Spec.** Unpacks the same decomposition; for condition (4), a failed
  conflict check gives via `List.all_eq_false` a coordinate where
  `¬ (p5Cyc 7 ... < 2)`, hence `2 ≤ p5Cyc 7 ...` by `omega`.
- **Completeness.** `p5RowValid_encodePoint` gives row validity; the round
  trip `p5RowToPoint_encodePoint` plus `List.map_map`/`List.map_id` shows
  `(p5EncodeList d S).map (p5RowToPoint d) = S`; then
  `p5AllDistinctB_complete` and the packing's non-conflict property give
  the remaining two conjuncts. Note `p5CheckZ7_complete` (and `spec`) use
  `Classical.choice` only through `by_cases` on function equality; this is
  inside the permitted axiom set.
- **Faithful conversion on valid rows.** `p5RowToPoint_val_of_valid` shows
  that for a valid row, the `% 7` fallback never fires and
  `(p5RowToPoint d row i).val = row.get ⟨i.val, _⟩`, i.e. the mapped point
  is exactly the row's integer coordinates.

## Moved non-proof diagnostics (`diagnostics/eval_receipts.lean`)

The Round-1 `#eval` smoke-test commands were moved verbatim out of the
manifest-listed primary into `diagnostics/eval_receipts.lean`, which is
labelled NON-PROOF DIAGNOSTICS; not part of the kernel-checked proof set.
That file is not listed in `lean_manifest.json` and is not scanned/checked
as proof evidence. The Round-1 receipt outputs were:
`true, false, true, false, false, false, false, true`
(for `p5CheckZ7 1 [[0],[2],[4]]`, `1 [[0],[1]]`, `2 [[0,0],[2,0],[0,2]]`,
`2 [[0,0],[2,0],[0,1]]`, `2 [[0,0],[0,0],[2,2]]`, `1 [[7]]`, `2 [[0]]`,
`0 []`). The Round-2 `compile.log` contains only the 14 `#print axioms`
lines. The kernel-checked theorems above are the evidence.

## Honest status, scope limits, blockers

- **Compiled:** everything in `lq-p5-w14.lean` compiles under
  `/opt/homebrew/bin/lean` (Lean 4.32.2) with exit code 0 and no warnings or
  errors in `compile.log` (only the 14 `#print axioms` lines).
- **Round-2 strict verification:** `checks/verify_lower_and_quantum.py`
  v1.1.0 with `--manifest ... --rerun-lean --json-out ...` reports
  `ok: true` (76 checks, 0 bad; summary checked=1, passed=1, failed=0);
  source static scan: zero forbidden-token hits; imports: `Init`, `Init.Omega` only.
- **Not attempted / out of scope:** formalizing the continuous-torus
  blow-up theorem, the `ThetaGe`/`ThetaGeRat` lift, or any specific
  record witness. This deliverable is exactly the discrete `Z_7^d` Bool
  checker and its soundness (plus optional completeness).
- **Blockers:** none.
