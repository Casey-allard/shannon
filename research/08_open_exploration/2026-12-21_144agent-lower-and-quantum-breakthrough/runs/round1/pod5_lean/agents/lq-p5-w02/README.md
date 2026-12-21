# lq-p5-w02 — `torus_defs` (Pod 5, pure Lean 4.32.2 `Init`)

## Task

Copy the canonical definitions from `WORKER_BRIEF.md` §3 into a self-contained
Lean 4.32.2 file (only `import Init` and `import Init.Omega`) and formalize the
foundational structural lemmas for the torus / discrete `Z_7^d` packing
vocabulary.

## Files

- `lq-p5-w02.lean` — definitions and all theorems below; zero `sorry`, zero
  `admit`, no `axiom` declarations, no `unsafe`, no `partial`, no
  `native_decide`.
- `compile.log` — exact stdout+stderr of
  `cd <this dir> && /opt/homebrew/bin/lean lq-p5-w02.lean`
  (includes all `#print axioms` lines).
- `axioms.log` — the `#print axioms` lines extracted from `compile.log`.
- `submission.json` — machine-readable summary.

## Environment / compile

- Lean: `/opt/homebrew/bin/lean` — Lean 4.32.2 (arm64-apple-darwin24.6.0,
  commit f3b06c705e6c85f5314019d5d3baab0fec5b580c).
- Imports: `import Init`, `import Init.Omega` (just for the `omega` tactic).
- Command (run in this agent directory):
  `cd <agentdir> && /opt/homebrew/bin/lean lq-p5-w02.lean > compile.log 2>&1; echo $?`
- **Exit code: 0.** No errors, no warnings, no `sorry`.

## Copied definitions (namespace `Pod5`)

- `p5Cyc (n a b : Nat) : Nat := let d := (a + n - b) % n; min d (n - d)`
- `TorusPoint (q d : Nat) := Fin d → Fin (7 * q)`
- `p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop :=
  ∀ i : Fin d, p5Cyc (7 * q) (x i).val (y i).val < 2 * q`
- `p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5TorusConflict q d x y`
- `Z7Point (d : Nat) := Fin d → Fin 7`
- `p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, p5Cyc 7 (x i).val (y i).val < 2`
- `p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ p5Z7Conflict d x y`
- `ThetaGe (M d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k`
- `ThetaGeRat (a b d : Nat) : Prop :=
  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),
    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length`

One helper definition is also included: `p5Z7PointZero (d : Nat) (hd : d = 0) :
Z7Point d` (the unique point of `Z_7^0`).

## Exported theorems (all compiled, zero `sorry`)

1. **Resolution `q = 1` is the discrete `C_7^{⊠d}` problem**
   - `Pod5.p5TorusPacking_one_iff (d : Nat) (S : List (Z7Point d)) :
     p5TorusPacking 1 d S ↔ p5Z7Packing d S`
   - Proof: `Iff.rfl` — `TorusPoint 1 d` reduces to `Z7Point d` and the
     resolution-1 conflict is definitionally `p5Z7Conflict`.

2. **Pairwise characterization of `Z_7^d` packings**
   - `Pod5.p5Z7Packing_pairwise (d : Nat) (S : List (Z7Point d)) :
     p5Z7Packing d S ↔ S.Nodup ∧
       List.Pairwise (fun x y => ¬ p5Z7Conflict d x y) S`
   - Proof idea: `List.pairwise_iff_forall_sublist` turns the all-pairs
     condition into `[a,b] <+ S`; `S.Nodup` supplies `a ≠ b`. Conversely,
     `List.Pairwise` only gives the relation in list order, so the helper
     `p5Pairwise_rel_of_mem_ne` upgrades it using symmetry of
     `p5Z7Conflict` (`p5Z7Conflict_symm`, proved from `p5Cyc_symm` on the
     valid range).

3. **Constructors / sublists**
   - `Pod5.p5Z7Packing_nil (d : Nat) : p5Z7Packing d []`
   - `Pod5.p5Z7Packing_singleton {d : Nat} (x : Z7Point d) :
     p5Z7Packing d [x]`
   - `Pod5.p5Z7Packing_sublist {d : Nat} {S T : List (Z7Point d)}
     (hsub : List.Sublist T S) (hS : p5Z7Packing d S) : p5Z7Packing d T`
   - `Pod5.p5Z7Packing_take {d : Nat} (i : Nat) {S : List (Z7Point d)}
     (hS : p5Z7Packing d S) : p5Z7Packing d (S.take i)`
   - `Pod5.p5Z7Packing_drop {d : Nat} (i : Nat) {S : List (Z7Point d)}
     (hS : p5Z7Packing d S) : p5Z7Packing d (S.drop i)`
   - Torus analogues:
     `Pod5.p5TorusPacking_nil (q d : Nat) : p5TorusPacking q d []`,
     `Pod5.p5TorusPacking_singleton {q d : Nat} (x : TorusPoint q d) :
     p5TorusPacking q d [x]`.

4. **Useful cyclic-distance facts**
   - `Pod5.p5Cyc_self (n a : Nat) : p5Cyc n a a = 0`
   - `Pod5.p5Cyc_symm {n a b : Nat} (ha : a < n) (hb : b < n) :
     p5Cyc n a b = p5Cyc n b a`
   - `Pod5.p5Z7Conflict_self {d : Nat} (x : Z7Point d) :
     p5Z7Conflict d x x`
   - `Pod5.p5Z7Conflict_symm {d : Nat} (x y : Z7Point d) :
     p5Z7Conflict d x y ↔ p5Z7Conflict d y x`

5. **Zero-dimensional degeneration**
   - `Pod5.p5Z7Point_zero_eq (x y : Z7Point 0) : x = y`
   - `Pod5.p5Z7Point_zero_nodup_length_le_one {S : List (Z7Point 0)}
     (h : S.Nodup) : S.length ≤ 1`
   - `Pod5.p5ThetaGe_zero (M : Nat) : ThetaGe M 0 ↔ M ≤ 1`
   - Proof idea: `Z_7^0` is a singleton, so a `Nodup` list over it has
     length at most 1; conversely `M = 0` or `M = 1` is realized in every
     power by `[]` / the singleton unique point.

## Axioms

Every exported theorem was checked with `#print axioms` at the bottom of
`lq-p5-w02.lean`; exact lines are in `axioms.log`. Only `propext` and
`Quot.sound` occur (both allowed); `p5TorusPacking_one_iff` depends on no
axioms at all. No `Classical.choice`, no `sorryAx`, no `Lean.ofReduceBool`.
Exact per-theorem axiom lists are also in `submission.json`.

## What compiled / what did not

- All required items 1, 2, 3 and the optional zero-dimensional item
  `p5ThetaGe_zero` compiled with exit code 0 and zero `sorry`.
- The optional item 4 torus floor-map (`u ↦ u / q` sends a resolution-`q`
  torus packing injectively to a same-size `Z_7^d` packing) and a separate
  `p5TorusPacking_length` theorem were not formalized in this worker file;
  they remain available for another worker / round. No false or partial
  statement about them is claimed here.

## Honest status

`proved (Lean)` — all listed theorems are kernel-checked by Lean 4.32.2 with
only `Init` / `Init.Omega`, zero `sorry`, and axioms contained in
`{propext, Quot.sound}`.
