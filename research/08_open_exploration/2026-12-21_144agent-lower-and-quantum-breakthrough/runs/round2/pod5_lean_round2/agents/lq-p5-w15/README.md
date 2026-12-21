# lq-p5-w15 — `torus_checker` (Round 2, R2-7 clean copy)

**Agent:** `lq-p5-w15` (Pod 5, pure Lean 4.32.2 lower-bound formalizer, Round 2)
**Round-2 directory:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w15/`

## Round-2 note

The primary Lean module `lq-p5-w15.lean` is a clean copy of the Round-1
module `runs/round1/pod5_lean/agents/lq-p5-w15/lq-p5-w15.lean` read-only from
Round 1. Cleanup applied for strict verifier v1.1.0:

- All 8 `#eval` receipt commands (and their explanatory comments) were removed
  from the primary module and moved **verbatim** into
  `diagnostics/eval_receipts.lean`, which is clearly labelled
  "Non-proof diagnostics; not part of the kernel-checked proof set". That file
  is **not** listed in `lean_manifest.json`; it is a runnable non-proof
  diagnostic only (its output is `true,false,false,false,false,false,true,true`).
- The three kernel-checked `example … := by decide` fixtures remain in the
  primary module (they are proofs, not `#eval` commands, and print nothing).
- **Theorem statements and proofs are unchanged from Round 1.**
- `compile.log` now contains only the two `#print axioms` lines (no `#eval`
  outputs, no warnings, no errors).

## Task

Build a self-contained, computable `Bool` verifier `p5CheckTorus` for exact
rational continuous-torus packings supplied in integer-scaled form, and prove
its soundness in pure Lean 4.32.2 (`Init` only, no Mathlib/Std/Lake, zero
`sorry`/`admit`/`axiom`/`native_decide`).

## Files

- `lq-p5-w15.lean` — primary module: canonical definitions, checker, proofs,
  three kernel-checked `by decide` fixtures, `#print axioms`.
- `compile.log` — exact stdout+stderr of
  `/opt/homebrew/bin/lean lq-p5-w15.lean`; contains only `#print axioms` lines.
- `exit_code.txt` — `0`.
- `axioms.log` — exact `#print axioms` lines (same two lines as compile.log).
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
  (`claim_id: pod5r2-lq-p5-w15`).
- `verifier_result.json` — strict verifier output (`ok: true`,
  `accepted: true`, zero static hits, replay clean).
- `diagnostics/eval_receipts.lean` — non-proof runtime diagnostics moved from
  Round 1; not in manifest, not part of the proof set.
- `README.md`, `submission.json`.

## Canonical vocabulary (WORKER_BRIEF §3, unchanged)

- `p5Cyc (n a b : Nat) : Nat := let d := (a + n - b) % n; min d (n - d)`
- `TorusPoint (q d : Nat) := Fin d → Fin (7 * q)`
- `p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q`
- `p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y`
- Discrete vocabulary: `Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`,
  `ThetaGeRat` (as in WORKER_BRIEF §3).

## Executable checker (unchanged)

- `p5RowOk q d l : Bool` — `l.length == d` and every entry `< 7*q`.
- `p5RowsConflict q a b : Bool` — `true` iff every coordinate has
  `p5Cyc (7*q) a_i b_i < 2*q`.
- `p5AllPairsNonConflict q pts : Bool` — every ordered pair of rows is either
  equal (`==`) or non-conflicting (`!p5RowsConflict`).
- `rowToPoint q d hq l : TorusPoint q d` — maps a well-formed row to
  `fun i => ⟨l.getD i.val 0 % (7*q), _⟩`.

```lean
def p5CheckTorus (q d : Nat) (pts : List (List Nat)) : Bool :=
  decide (0 < q) &&
  pts.all (fun l => p5RowOk q d l) &&
  decide (pts.Nodup) &&
  p5AllPairsNonConflict q pts
```

## Exported theorems (unchanged from Round 1)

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
  converted coordinate value equals the original list entry.
- `rowsConflict_iff`: by induction on `d`, `p5RowsConflict q a b = true` iff
  `p5TorusConflict q d (rowToPoint … a) (rowToPoint … b)` for equal-length
  well-formed rows (via `Fin.forall_fin_succ` and head/tail lemmas).
- `rowToPoint_inj`: on well-formed rows, equality of converted functions
  implies equality of the original row lists (`List.ext_getElem`).
- Soundness: decompose `p5CheckTorus = true`; set
  `S := pts.map (rowToPoint q d hq)`; `Nodup` from `pts.Nodup` via
  `List.Pairwise.imp_of_mem` + `rowToPoint_inj` and `List.Pairwise.map`;
  non-conflict via the all-pairs check and `rowsConflict_iff` contrapositive.
- Completeness: unfold the `&&` chain, use `List.all_eq_true.mpr` and
  `beq_iff_eq`, apply `rowsConflict_iff` contrapositively on distinct rows.

## Compilation, axioms, and strict verification

- Compile from this directory:
  `/opt/homebrew/bin/lean lq-p5-w15.lean > compile.log 2>&1; echo $? > exit_code.txt`
- **Exit code: 0**; `compile.log` has exactly the two `#print axioms` lines
  (no warnings, no `#eval` output):

```
'Pod5.p5CheckTorus_sound' depends on axioms: [propext, Classical.choice, Quot.sound]
'Pod5.p5CheckTorus_complete' depends on axioms: [propext, Classical.choice, Quot.sound]
```

- Axioms for both exported theorems: `{propext, Classical.choice, Quot.sound}`
  (allowed set; no `sorryAx`, no `Lean.ofReduceBool`, no custom axioms).
- Static scan: zero forbidden-token hits; imports only `Init`, `Init.Omega`.
- Strict verifier (run from campaign root):

```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round2/pod5_lean_round2/agents/lq-p5-w15/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round2/pod5_lean_round2/agents/lq-p5-w15/verifier_result.json
```

  Result: **`ok: true`**, `accepted: true`, `status: verified`,
  `summary: checked=1, passed=1, failed=0`; static forbidden-token hits: none;
  `--rerun-lean` replay clean under pinned Lean 4.32.2
  (`/Users/casey.allard/.elan/toolchains/leanprover--lean4---v4.32.2/bin/lean`,
  commit `f3b06c705e6c85f5314019d5d3baab0fec5b580c`); parsed axioms match
  claimed axioms for both declarations.
- Round-1 runtime receipts (non-proof, for provenance) are in
  `diagnostics/eval_receipts.lean`; running
  `/opt/homebrew/bin/lean diagnostics/eval_receipts.lean` prints
  `true, false, false, false, false, false, true, true` and exits 0.

## Honest status

`proved (Lean)` for the compiled soundness and well-formed-row completeness
theorems, unchanged from Round 1. The three primary `example … := by decide`
fixtures are kernel-checked. The `diagnostics/eval_receipts.lean` output is a
non-proof diagnostic and is not claimed as evidence in the proof set. No
numeric lower-bound record (`ThetaGe`) is proved here; this is checker
infrastructure. No blockers.
