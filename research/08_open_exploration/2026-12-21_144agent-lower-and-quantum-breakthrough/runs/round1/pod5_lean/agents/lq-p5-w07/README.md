# lq-p5-w07 — `prod_append`: coordinate concatenation for strong-product Cartesian products

**Agent:** `lq-p5-w07` (Pod 5, worker 07)
**Task:** `prod_append`
**Status:** proved (Lean), compiled, exit code `0`
**Lean:** 4.32.2 (arm64-apple-darwin24.6.0), `/opt/homebrew/bin/lean`
**Imports:** `Init`, `Init.Omega` (core Init only; no Mathlib / Std / Lake / packages)
**Compiled file:** `lq-p5-w07.lean` (143 lines)

## What was done

`lq-p5-w07.lean` copies the canonical Pod-5 vocabulary of `WORKER_BRIEF.md` §3
into `namespace Pod5`:

- `p5Cyc (n a b : Nat) : Nat`
- `TorusPoint (q d : Nat) : Type` (`:= Fin d → Fin (7 * q)`)
- `p5TorusConflict (q d : Nat) (x y : TorusPoint q d) : Prop`
- `p5TorusPacking (q d : Nat) (S : List (TorusPoint q d)) : Prop`
- `Z7Point (d : Nat) : Type` (`:= Fin d → Fin 7`)
- `p5Z7Conflict (d : Nat) (x y : Z7Point d) : Prop`
- `p5Z7Packing (d : Nat) (S : List (Z7Point d)) : Prop`
- `ThetaGe (M d : Nat) : Prop`
- `ThetaGeRat (a b d : Nat) : Prop`

and then adds the coordinate-concatenation infrastructure for strong-product
Cartesian products. The concatenation is defined for an arbitrary type `α : Type`
(no universe or typeclass trouble arose; both `Fin 7` and `Fin (7 * q)` are in
`Type`, so the same `p5Cat` serves the discrete and torus settings):

```lean
def p5Cat {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) :
    Fin (d1 + d2) → α :=
  fun i => Fin.addCases (motive := fun _ => α) (fun j => x j) (fun j => y j) i
```

`Fin.addCases` splits `i : Fin (d1 + d2)` into the left block
`Fin.castAdd d2 j` (`j : Fin d1`) and the right block `Fin.natAdd d1 j`
(`j : Fin d2`); the definition sends the left block to `x` and the right block
to `y`.

## Exact exported theorem statements

All in `namespace Pod5`. Axioms for every theorem (from `#print axioms`, see
`axioms.log`): `[propext, Quot.sound]`. No `Classical.choice` is used. No theorem
depends on anything outside `{propext, Classical.choice, Quot.sound}`.

1. `Pod5.p5Cat_left`
   ```lean
   theorem p5Cat_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
       (j : Fin d1) :
       p5Cat x y (Fin.castAdd d2 j) = x j
   ```
   Proof: `simp [p5Cat]` using the core simp lemma `Fin.addCases_left`.

2. `Pod5.p5Cat_right`
   ```lean
   theorem p5Cat_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
       (j : Fin d2) :
       p5Cat x y (Fin.natAdd d1 j) = y j
   ```
   Proof: `simp [p5Cat]` using the core simp lemma `Fin.addCases_right`.

3. `Pod5.p5Cat_inj`
   ```lean
   theorem p5Cat_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
       (h : p5Cat x y = p5Cat x' y') : x = x' ∧ y = y'
   ```
   Proof: function extensionality (`funext`), then apply `congrFun h` at
   `Fin.castAdd d2 j` (left component) and at `Fin.natAdd d1 j` (right
   component), rewriting with `p5Cat_left` / `p5Cat_right`.

4. `Pod5.p5Cat_eq_iff` (bonus corollary, the converse of `p5Cat_inj`)
   ```lean
   theorem p5Cat_eq_iff {α : Type} {d1 d2 : Nat} (x x' : Fin d1 → α) (y y' : Fin d2 → α) :
       p5Cat x y = p5Cat x' y' ↔ x = x' ∧ y = y'
   ```
   Proof: forward direction is `p5Cat_inj`; backward direction rewrites with the
   two component equalities.

5. `Pod5.p5Z7Conflict_cat_iff`
   ```lean
   theorem p5Z7Conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
       p5Z7Conflict (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
         p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y'
   ```
   Proof: forward direction applies the hypothesis at every `Fin.castAdd d2 j`
   and every `Fin.natAdd d1 j` and rewrites with `p5Cat_left` / `p5Cat_right`.
   Backward direction uses `Fin.addCases` on the coordinate `i`; in the left
   branch `p5Cat x y` reduces to `x`, in the right branch to `y`.

6. `Pod5.p5TorusConflict_cat_iff`
   ```lean
   theorem p5TorusConflict_cat_iff (q d1 d2 : Nat)
       (x x' : TorusPoint q d1) (y y' : TorusPoint q d2) :
       p5TorusConflict q (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
         p5TorusConflict q d1 x x' ∧ p5TorusConflict q d2 y y'
   ```
   Proof: identical to (5), at fixed resolution `q`, with `p5Cyc (7 * q) _ _ < 2 * q`
   in place of `p5Cyc 7 _ _ < 2`.

## Compilation and axiom check

Command (run from this directory):

```sh
/opt/homebrew/bin/lean lq-p5-w07.lean > compile.log 2>&1
```

**Exit code: `0`.** `compile.log` contains exactly the six `#print axioms` lines
below (no errors, no warnings); `axioms.log` is the extracted axiom report.

```
'Pod5.p5Cat_left' depends on axioms: [propext, Quot.sound]
'Pod5.p5Cat_right' depends on axioms: [propext, Quot.sound]
'Pod5.p5Cat_inj' depends on axioms: [propext, Quot.sound]
'Pod5.p5Cat_eq_iff' depends on axioms: [propext, Quot.sound]
'Pod5.p5Z7Conflict_cat_iff' depends on axioms: [propext, Quot.sound]
'Pod5.p5TorusConflict_cat_iff' depends on axioms: [propext, Quot.sound]
```

Static hygiene: no `sorry`, `admit`, `axiom` declaration, `native_decide`,
`unsafe`, or `partial` token occurs anywhere in `lq-p5-w07.lean` (the only
occurrences of the word "axioms" are the six required `#print axioms` lines).

SHA-256:

- `lq-p5-w07.lean`: `566b814be48c73b9e626415b234aa7f23d9483dbff07b50719cb5c8e299786b4`
- `compile.log`: `7038e45d83025cd4231bdf4c5a3bd1203fbd3cb4d55a6d99831e5c72e6528d15`
- `axioms.log`: `7038e45d83025cd4231bdf4c5a3bd1203fbd3cb4d55a6d99831e5c72e6528d15`

## Proof idea / why it matters

The map `(x, y) ↦ p5Cat x y` is a bijection between
`(Fin d1 → α) × (Fin d2 → α)` and `Fin (d1 + d2) → α` whose inverse is block
restriction along `Fin.castAdd` / `Fin.natAdd` (`p5Cat_eq_iff`, `p5Cat_inj`).
Because both conflict predicates are universal quantifications over coordinates,
`p5Z7Conflict` and `p5TorusConflict` split as a conjunction over the two blocks.
Hence a strong-product Cartesian product of two non-conflicting sets is
non-conflicting coordinatewise, which is the combinatorial step behind
`C_7^{⊠d1} ⊠ C_7^{⊠d2} = C_7^{⊠(d1+d2)}` and behind iterated products of
packings. All statements are purely structural; the proofs are kernel-checked
and depend only on `[propext, Quot.sound]`.

## What compiled / what did not / blockers

- Compiled: all definitions above and all six theorems, exit code 0.
- Not attempted: packing-level corollaries (list `Nodup` products, `ThetaGe`
  product closure, floor-map theorem); these are outside this worker's assigned
  `prod_append` task and were left to the relevant workers.
- Blockers: **none**.

## Files

- `lq-p5-w07.lean` — primary Lean source.
- `compile.log` — exact stdout+stderr of the compiling `/opt/homebrew/bin/lean` run.
- `axioms.log` — exact `#print axioms` lines for all six exported theorems.
- `README.md` — this file.
- `submission.json` — machine-readable submission record.
