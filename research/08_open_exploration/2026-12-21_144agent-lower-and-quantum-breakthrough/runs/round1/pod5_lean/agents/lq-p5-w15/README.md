# lq-p5-w15 — `torus_checker`

**Agent:** `lq-p5-w15` (Pod 5, pure Lean 4.32.2 lower-bound formalizer)
**Directory:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod5_lean/agents/lq-p5-w15/`

## Task

Build a self-contained, computable `Bool` verifier `p5CheckTorus` for exact
rational continuous-torus packings supplied in integer-scaled form, and prove
its soundness in pure Lean 4.32.2 (`Init` only, no Mathlib/Std/Lake, zero
`sorry`/`admit`/`axiom`/`native_decide`).

## Files

- `lq-p5-w15.lean` — everything (definitions, checker, proofs, `#eval`
  examples, `#print axioms`); compiled file.
- `compile.log` — exact stdout+stderr of `/opt/homebrew/bin/lean lq-p5-w15.lean`.
- `axioms.log` — exact `#print axioms` lines for both exported theorems.
- `README.md` — this file.
- `submission.json` — machine-readable summary.

## Canonical vocabulary (WORKER_BRIEF §3, copied verbatim)

- `p5Cyc (n a b : Nat) : Nat := let d := (a + n - b) % n; min d (n - d)`
- `TorusPoint (q d : Nat) := Fin d → Fin (7 * q)`
- `p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q`
- `p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y`
- Discrete vocabulary: `Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`,
  `ThetaGeRat` (as in WORKER_BRIEF §3).

A numerator `u` represents the real coordinate `u/(2q)` modulo `7/2`, with
`u ∈ {0, …, 7q−1}`.

## Executable checker

- `p5RowOk q d l : Bool` — `l.length == d` and every entry `< 7*q`.
- `p5RowsConflict q a b : Bool` — `true` iff every coordinate has
  `p5Cyc (7*q) a_i b_i < 2*q`.
- `p5AllPairsNonConflict q pts : Bool` — every ordered pair of rows is either
  equal (`==`) or non-conflicting (`!p5RowsConflict`).
- `rowToPoint q d hq l : TorusPoint q d` (needs `hq : 0 < q`) — maps a row to
  `fun i => ⟨l.getD i.val 0 % (7*q), _⟩`; the modulo is the identity on
  well-formed rows.

```lean
def p5CheckTorus (q d : Nat) (pts : List (List Nat)) : Bool :=
  decide (0 < q) &&
  pts.all (fun l => p5RowOk q d l) &&
  decide (pts.Nodup) &&
  p5AllPairsNonConflict q pts
```

It returns `true` only if: `q > 0`; every row has length `d`; every entry is
`< 7*q`; the rows (hence, on well-formed rows, the converted points) are
pairwise distinct; and for every pair of distinct points there is a coordinate
`i` with `p5Cyc (7*q) (x i) (y i) ≥ 2*q`.

## Exported theorems

1. **Soundness** (`Pod5.p5CheckTorus_sound`):

```lean
theorem p5CheckTorus_sound (q d : Nat) (pts : List (List Nat))
    (h : p5CheckTorus q d pts = true) :
    ∃ S : List (TorusPoint q d), p5TorusPacking q d S ∧ S.length = pts.length
```

2. **Completeness on well-formed rows** (`Pod5.p5CheckTorus_complete`):

```lean
theorem p5CheckTorus_complete (q d : Nat) (pts : List (List Nat))
    (hq : 0 < q)
    (hrows : ∀ l ∈ pts, p5RowOk q d l = true)
    (hnodup : pts.Nodup)
    (hpack : ∀ a ∈ pts, ∀ b ∈ pts, a ≠ b →
      ¬ p5TorusConflict q d (rowToPoint q d hq a) (rowToPoint q d hq b)) :
    p5CheckTorus q d pts = true
```

## Proof idea

- `rowOk_length` / `rowOk_entry`: from `p5RowOk = true` extract `l.length = d`
  and all entries `< 7*q`.
- `rowToPoint_val_eq_getElem`: on a well-formed row of length `d`, the
  converted coordinate value equals the original list entry
  (`getD … % (7*q) = l[i]` because the entry is `< 7*q`).
- `rowsConflict_iff`: by induction on `d`, `p5RowsConflict q a b = true` iff
  `p5TorusConflict q d (rowToPoint … a) (rowToPoint … b)` for equal-length
  well-formed rows. Uses `Fin.forall_fin_succ` and the head/tail lemmas for
  `rowToPoint`.
- `rowToPoint_inj`: on well-formed rows, equality of converted functions
  implies equality of the original row lists (`List.ext_getElem`).
- Soundness: decompose `p5CheckTorus = true` into `(hq, hrows, hnodup, hpairs)`.
  Set `S := pts.map (rowToPoint q d hq)`. `Nodup` follows from `pts.Nodup` via
  `List.Pairwise.imp_of_mem` + `rowToPoint_inj` and `List.Pairwise.map`.
  For non-conflict, pull back `x, y ∈ S` to rows `a, b ∈ pts`; distinctness of
  points gives `a ≠ b`; the all-pairs check gives `p5RowsConflict q a b = false`,
  while a conflict would give `= true` via `rowsConflict_iff`, contradiction.
- Completeness: unfold the right-associated `&&` chain; use
  `List.all_eq_true.mpr` and `beq_iff_eq`; for distinct rows apply
  `rowsConflict_iff` contrapositively.

## Compilation and evidence

- Command (from this directory):
  `cd <agentdir> && /opt/homebrew/bin/lean lq-p5-w15.lean > compile.log 2>&1; echo $?`
- **Exit code: 0**; compile.log contains no warnings/errors.
- `#eval` outputs captured in `compile.log` (in file order):

| expression | expected | output |
|---|---|---|
| `p5CheckTorus 2 1 [[0],[4]]` | true | `true` |
| `p5CheckTorus 2 1 [[0],[3]]` | false | `false` |
| `p5CheckTorus 2 1 [[0],[0]]` | false | `false` |
| `p5CheckTorus 2 2 [[0],[4]]` | false | `false` |
| `p5CheckTorus 2 1 [[0],[14]]` | false | `false` |
| `p5CheckTorus 0 1 [[0]]` | false | `false` |
| `p5CheckTorus 2 1 []` | true | `true` |
| `p5CheckTorus 2 1 [[0],[4],[8]]` | true | `true` |

  In addition, the first three fixtures are kernel-checked with `by decide`
  (not `native_decide`): `example : p5CheckTorus 2 1 [[0],[4]] = true := by decide`,
  and the two failing fixtures `= false`.
- `#print axioms` (see `axioms.log`):

```
'Pod5.p5CheckTorus_sound' depends on axioms: [propext, Classical.choice, Quot.sound]
'Pod5.p5CheckTorus_complete' depends on axioms: [propext, Classical.choice, Quot.sound]
```

  Both use only the allowed axiom set `{propext, Classical.choice, Quot.sound}`;
  no `sorryAx`, no `Lean.ofReduceBool`, no custom axioms.
- Forbidden constructs: none. File uses only `Init` and `Init.Omega`
  (`omega`), `decide`, `simp`, `rw`, `List` lemmas. Helper lemmas are
  `private`; the two exported theorems above are the only public theorems.

## Honest status

`proved (Lean)` for the compiled soundness theorem and the well-formed-row
completeness theorem. The `#eval` checks are runtime sanity checks only (not
proofs); the three `example … := by decide` fixtures are kernel-checked.
No lower-bound record value (`ThetaGe`) is proved here — this deliverable is
the verified checker infrastructure for exact rational torus witnesses. No
blockers.
