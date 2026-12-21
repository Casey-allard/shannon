# lq-p5-w08 — Supermultiplicativity of discrete `Z_7` packings

## Task

Prove in standalone pure Lean 4.32.2 (`Init` only) that the Cartesian product of
a `d1`-dimensional discrete `Z_7` packing of size `M1` and a `d2`-dimensional
discrete `Z_7` packing of size `M2` is a `(d1+d2)`-dimensional packing of size
`M1 * M2`, using an explicit concatenated-tuple product list.

## Environment and compile result

- Compiler: `/opt/homebrew/bin/lean` (Lean 4.32.2).
- Imports: `Init`, `Init.Omega` only.
- Command (run from this agent directory):
  `cd <agentdir> && /opt/homebrew/bin/lean lq-p5-w08.lean > compile.log 2>&1`
- **Shell exit code: 0.**
- No `sorry`, `admit`, `axiom` declarations, `unsafe`, `partial`, or
  `native_decide`.
- File sha256: `cd7774d270d36486d782ed150149413e3f360b81ac3d38d5347bad730269b411`.

## Definitions

All canonical definitions of `WORKER_BRIEF.md` §3 are copied verbatim into
namespace `Pod5`: `p5Cyc`, `TorusPoint`, `p5TorusConflict`, `p5TorusPacking`,
`Z7Point`, `p5Z7Conflict`, `p5Z7Packing`, `ThetaGe`, `ThetaGeRat`.

Additional definitions for this task:

```lean
/-- Concatenate a `Z_7^{d1}` point and a `Z_7^{d2}` point. -/
def p5Cat {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) : Z7Point (d1 + d2) :=
  fun i => Fin.addCases (motive := fun _ => Fin 7) x y i

/-- Explicit Cartesian-product list of concatenated tuples. -/
def p5ProductList {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  S.flatMap fun x => T.map fun y => p5Cat x y
```

`p5Cat x y` places `x` on the first `d1` coordinates (`Fin.castAdd`) and `y` on
the last `d2` coordinates (`Fin.natAdd`).

## Exact exported theorem statements

```lean
theorem p5Cat_castAdd {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (i : Fin d1) :
    p5Cat x y (Fin.castAdd d2 i) = x i

theorem p5Cat_natAdd {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) (j : Fin d2) :
    p5Cat x y (Fin.natAdd d1 j) = y j

theorem p5Z7Conflict_p5Cat {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    p5Z7Conflict (d1 + d2) (p5Cat x y) (p5Cat x' y') ↔
      p5Z7Conflict d1 x x' ∧ p5Z7Conflict d2 y y'

theorem p5Cat_injective {d1 d2 : Nat} {x x' : Z7Point d1} {y y' : Z7Point d2}
    (h : p5Cat x y = p5Cat x' y') : x = x' ∧ y = y'

theorem p5ProductList_length {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    (p5ProductList S T).length = S.length * T.length

theorem p5ProductList_mem {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    {u : Z7Point (d1 + d2)} :
    u ∈ p5ProductList S T ↔ ∃ x ∈ S, ∃ y ∈ T, p5Cat x y = u

theorem p5Row_nodup {d1 d2 : Nat} (x : Z7Point d1) {T : List (Z7Point d2)}
    (hT : T.Nodup) : (T.map fun y => p5Cat x y).Nodup

theorem p5Row_disjoint_product {d1 d2 : Nat} {x : Z7Point d1}
    {xs : List (Z7Point d1)} {T : List (Z7Point d2)} (hx : x ∉ xs) :
    ∀ a ∈ (T.map fun y => p5Cat x y), ∀ b ∈ p5ProductList xs T, a ≠ b

theorem p5ProductList_nodup {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : S.Nodup) (hT : T.Nodup) : (p5ProductList S T).Nodup

theorem p5ProductList_noConflict {d1 d2 : Nat} {S : List (Z7Point d1)}
    {T : List (Z7Point d2)} (hS : p5Z7Packing d1 S) (hT : p5Z7Packing d2 T) :
    ∀ u ∈ p5ProductList S T, ∀ v ∈ p5ProductList S T, u ≠ v →
      ¬ p5Z7Conflict (d1 + d2) u v

theorem p5Z7Packing_product {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : p5Z7Packing d1 S) (hT : p5Z7Packing d2 T) :
    p5Z7Packing (d1 + d2) (p5ProductList S T) ∧
      (p5ProductList S T).length = S.length * T.length
```

## Proof idea

1. **Coordinate evaluation.** `p5Cat_castAdd` / `p5Cat_natAdd` evaluate the two
   blocks of a concatenated point.
2. **Conflict splitting.** Using `Fin.addCases` on every index of
   `Fin (d1+d2)`, `p5Z7Conflict_p5Cat` proves that the concatenated pair
   conflicts iff both coordinate blocks conflict.
3. **Injectivity.** Evaluating `congrFun h` at `Fin.castAdd d2 i` and
   `Fin.natAdd d1 j` recovers `x = x'` and `y = y'`.
4. **Membership and length.** `p5ProductList_mem` unpacks `List.flatMap` /
   `List.map`; `p5ProductList_length` follows by induction on `S`.
5. **Nodup.** A single row is injective in `y`, hence duplicate-free. Rows for
   distinct outer elements are disjoint by injectivity of `p5Cat`; induction on
   `S` with `List.nodup_append` yields `p5ProductList_nodup`.
6. **Non-conflict.** For distinct points `(x,y) ≠ (x',y')` in the product,
   injectivity gives `x ≠ x'` or `y ≠ y'` (via case split on `x = x'`).
   `p5Z7Conflict_p5Cat` plus the packing properties of `S` and `T` rules out a
   conflict in `p5ProductList_noConflict`.
7. The main theorem `p5Z7Packing_product` combines 5 and 6 with 4.

## Axiom status

`#print axioms` is included for all 11 exported theorems and captured in
`compile.log` / `axioms.log`. Every theorem depends only on
`{propext, Classical.choice, Quot.sound}` (in fact all except
`p5ProductList_noConflict` and `p5Z7Packing_product` use only
`{propext, Quot.sound}`). `Classical.choice` enters only through the case split
on equality of `Z7Point` functions; it is one of the allowed axioms.

## What compiled / what did not

Everything in `lq-p5-w08.lean` compiled with exit code 0; no parts were left
unproved and there are no `sorry`s. No blockers.
