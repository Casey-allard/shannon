# qd-p5-w06 Round 2 — n-ary rectangle union for pairwise-separated blocks

## Deliverable

`qd-p5-w06.lean` is a standalone pure Lean 4.32.2 module importing only
`Init` and `Init.Omega`. It extends the Round-1 composition library (same
namespace `Pod5Comp`, same definitions and all 38 Round-1 theorems) with 26 new
declarations for **n-ary rectangle union / pairwise-separated blocks**, a
rectangle-area sum law, and a kernel-checked concrete 3-block instantiation.
It is designed for the d10 `M=134753` nine-rectangle decomposition
`S = union_(i=0..8) RC_i x F_i` with all 36 unordered pairs row/column
cross-free.

- Compile command (this directory): `/opt/homebrew/bin/lean qd-p5-w06.lean`
- Exit code: `0` (`exit_code.txt`); wall time ~1.7 s (`time.log`)
- `compile.log` and `axioms.log` contain the 64 `#print axioms` lines for all
  exported theorems; axiom union is exactly
  `{propext, Classical.choice, Quot.sound}`.
- Zero `sorry`/`admit`/declared axioms/`native_decide`/`#eval`; static scan
  clean. Strict v1.1.0 manifest: `lean_manifest.json` (64 declarations).
- Source SHA-256: `1466c048f5f01c6eff7cacf7a3d6b41adacdd6e6dbd79dfa0c8abfc60cd2c915`.

Note: this Round-2 file is a standalone superset of the Round-1 module (the
Round-1 names are re-declared verbatim). Import/copy one or the other, not both
in the same namespace. The full file is self-contained and can be copied into
the full 9-rectangle certificate as-is; the new names are also listed below.

## Round-2 definitions (verbatim from source)

```lean
def absDiff (a b : Nat) : Nat := if a ≤ b then b - a else a - b

def cyc (n a b : Nat) : Nat := min (absDiff a b) (n - absDiff a b)

def Z7Point (d : Nat) := Fin d → Fin 7

def z7Conflict (d : Nat) (x y : Z7Point d) : Prop :=
  ∀ i : Fin d, cyc 7 (x i).val (y i).val < 2

def z7Packing (d : Nat) (S : List (Z7Point d)) : Prop :=
  S.Nodup ∧ ∀ x ∈ S, ∀ y ∈ S, x ≠ y → ¬ z7Conflict d x y

def catPoint {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α) :
    Fin (d1 + d2) → α :=
  fun i => Fin.addCases (fun j => x j) (fun j => y j) i

def pairList {α β : Type} : List α → List β → List (α × β)
  | [], _ => []
  | x :: xs, T => T.map (fun y => (x, y)) ++ pairList xs T

def prodList {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    List (Z7Point (d1 + d2)) :=
  (pairList S T).map (fun p => catPoint p.1 p.2)

def rectList {d1 d2 : Nat}
    (p : List (Z7Point d1) × List (Z7Point d2)) : List (Z7Point (d1 + d2)) :=
  prodList p.1 p.2

def rectUnion {d1 d2 : Nat}
    (pieces : List (List (Z7Point d1) × List (Z7Point d2))) : List (Z7Point (d1 + d2)) :=
  (pieces.map rectList).flatten

def rectNonconflict {d1 d2 : Nat}
    (p q : List (Z7Point d1) × List (Z7Point d2)) : Prop :=
  ∀ x ∈ rectList p, ∀ y ∈ rectList q, ¬ z7Conflict (d1 + d2) x y

def crossFree (d : Nat) (S T : List (Z7Point d)) : Prop :=
  ∀ s ∈ S, ∀ t ∈ T, s ≠ t → ¬ z7Conflict d s t

def z7Translate {d : Nat} (t x : Z7Point d) : Z7Point d :=
  fun i => ⟨((x i).val + (t i).val) % 7, Nat.mod_lt _ (by decide)⟩

def shiftedProdList {d1 d2 : Nat} (t : Z7Point d2)
    (S : List (Z7Point d1)) (T : List (Z7Point d2)) : List (Z7Point (d1 + d2)) :=
  prodList S (T.map (z7Translate t))

abbrev Rect (d1 d2 : Nat) := List (Z7Point d1) × List (Z7Point d2)

def rowsSeparated {d1 d2 : Nat} (p q : Rect d1 d2) : Prop :=
  crossFree d1 p.1 q.1 ∧ (∀ x ∈ p.1, ∀ x' ∈ q.1, x ≠ x')

def colsSeparated {d1 d2 : Nat} (p q : Rect d1 d2) : Prop :=
  crossFree d2 p.2 q.2 ∧ (∀ y ∈ p.2, ∀ y' ∈ q.2, y ≠ y')

def blocksCrossFree {d1 d2 : Nat} (p q : Rect d1 d2) : Prop :=
  crossFree d1 p.1 q.1 ∧ crossFree d2 p.2 q.2

def blocksPointDisjoint {d1 d2 : Nat} (p q : Rect d1 d2) : Prop :=
  ∀ z ∈ rectList p, ∀ w ∈ rectList q, z ≠ w

def blocksSeparated {d1 d2 : Nat} (p q : Rect d1 d2) : Prop :=
  blocksCrossFree p q ∧ blocksPointDisjoint p q

def blocksSideSeparated {d1 d2 : Nat} (p q : Rect d1 d2) : Prop :=
  rowsSeparated p q ∨ colsSeparated p q

def rectSizeSum {d1 d2 : Nat} : List (Rect d1 d2) → Nat
  | [] => 0
  | p :: ps => p.1.length * p.2.length + rectSizeSum ps

def exPt1 (k : Fin 7) : Z7Point 1 := fun _ => k

def exBlock0 : Rect 1 1 := ([exPt1 0], [exPt1 0])
def exBlock1 : Rect 1 1 := ([exPt1 2], [exPt1 2])
def exBlock2 : Rect 1 1 := ([exPt1 4], [exPt1 4])
def exBlocks : List (Rect 1 1) := [exBlock0, exBlock1, exBlock2]

```

The Round-2 predicates on a pair of rectangles `p = (X1,Y1)`, `q = (X2,Y2)`:

- `rowsSeparated p q`: `crossFree d1 X1 X2` and `X1, X2` are disjoint lists.
- `colsSeparated p q`: `crossFree d2 Y1 Y2` and `Y1, Y2` are disjoint lists.
- `blocksCrossFree p q`: both row and column factor lists are weakly
  cross-conflict-free (`crossFree` compares only distinct cross pairs).
- `blocksPointDisjoint p q`: the product point sets `rectList p` and
  `rectList q` are disjoint.
- `blocksSeparated p q = blocksCrossFree p q ∧ blocksPointDisjoint p q`.
- `blocksSideSeparated p q = rowsSeparated p q ∨ colsSeparated p q`.
- `rectSizeSum pieces = sum_i |A_i| * |B_i|`.
- `rectUnion_length : (rectUnion pieces).length = rectSizeSum pieces`.

## Exact exported theorem signatures (verbatim, proof bodies omitted)

All 64 exported theorems (38 Round-1 + 26 Round-2) are listed. Each theorem
also has a matching `#print axioms` line in the source and logs.

```lean
theorem absDiff_comm (a b : Nat) : absDiff a b = absDiff b a

theorem cyc_comm (n a b : Nat) : cyc n a b = cyc n b a

theorem cyc_self (n a : Nat) : cyc n a a = 0

theorem z7Conflict_comm {d : Nat} {x y : Z7Point d}
    (h : z7Conflict d x y) : z7Conflict d y x

theorem z7Conflict_self {d : Nat} (x : Z7Point d) : z7Conflict d x x

theorem z7Packing_nil (d : Nat) : z7Packing d []

theorem z7Packing_singleton {d : Nat} (x : Z7Point d) : z7Packing d [x]

theorem z7Packing_append {d : Nat} {S T : List (Z7Point d)}
    (hS : z7Packing d S) (hT : z7Packing d T)
    (hcross : ∀ s ∈ S, ∀ t ∈ T, ¬ z7Conflict d s t) :
    z7Packing d (S ++ T)

theorem z7Packing_append_of_disjoint {d : Nat} {S T : List (Z7Point d)}
    (hS : z7Packing d S) (hT : z7Packing d T)
    (hdisj : ∀ s ∈ S, ∀ t ∈ T, s ≠ t)
    (hcross : ∀ s ∈ S, ∀ t ∈ T, s ≠ t → ¬ z7Conflict d s t) :
    z7Packing d (S ++ T)

theorem nodup_map_of_injOn {α β : Type} {f : α → β} {S : List α}
    (hinj : ∀ x ∈ S, ∀ y ∈ S, f x = f y → x = y) (hS : S.Nodup) :
    (S.map f).Nodup

theorem catPoint_left {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d1) : catPoint x y (Fin.castAdd d2 j) = x j

theorem catPoint_right {α : Type} {d1 d2 : Nat} (x : Fin d1 → α) (y : Fin d2 → α)
    (j : Fin d2) : catPoint x y (Fin.natAdd d1 j) = y j

theorem catPoint_inj {α : Type} {d1 d2 : Nat} {x x' : Fin d1 → α} {y y' : Fin d2 → α}
    (h : catPoint x y = catPoint x' y') : x = x' ∧ y = y'

theorem z7Conflict_cat_iff {d1 d2 : Nat} (x x' : Z7Point d1) (y y' : Z7Point d2) :
    z7Conflict (d1 + d2) (catPoint x y) (catPoint x' y') ↔
      z7Conflict d1 x x' ∧ z7Conflict d2 y y'

theorem pairList_mem {α β : Type} {S : List α} {T : List β} {a : α} {b : β} :
    (a, b) ∈ pairList S T ↔ a ∈ S ∧ b ∈ T

theorem pairList_length {α β : Type} (S : List α) (T : List β) :
    (pairList S T).length = S.length * T.length

theorem pairList_nodup {α β : Type} {S : List α} {T : List β}
    (hS : S.Nodup) (hT : T.Nodup) : (pairList S T).Nodup

theorem prodList_length {d1 d2 : Nat} (S : List (Z7Point d1)) (T : List (Z7Point d2)) :
    (prodList S T).length = S.length * T.length

theorem prodList_mem_iff {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    {z : Z7Point (d1 + d2)} :
    z ∈ prodList S T ↔ ∃ x ∈ S, ∃ y ∈ T, z = catPoint x y

theorem prodList_nodup {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : S.Nodup) (hT : T.Nodup) : (prodList S T).Nodup

theorem z7Packing_product {d1 d2 : Nat} {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : z7Packing d1 S) (hT : z7Packing d2 T) :
    z7Packing (d1 + d2) (prodList S T) ∧
      (prodList S T).length = S.length * T.length

theorem z7Nonconflict_of_crossFree_disjoint {d : Nat} {S T : List (Z7Point d)}
    (hcf : crossFree d S T) (hdisj : ∀ s ∈ S, ∀ t ∈ T, s ≠ t) :
    ∀ s ∈ S, ∀ t ∈ T, ¬ z7Conflict d s t

theorem rectNonconflict_of_left {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hX : ∀ x ∈ X1, ∀ x' ∈ X2, ¬ z7Conflict d1 x x') :
    rectNonconflict (X1, Y1) (X2, Y2)

theorem rectNonconflict_of_right {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hY : ∀ y ∈ Y1, ∀ y' ∈ Y2, ¬ z7Conflict d2 y y') :
    rectNonconflict (X1, Y1) (X2, Y2)

theorem rectNonconflict_of_left_crossFree {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hX : crossFree d1 X1 X2) (hXdisj : ∀ x ∈ X1, ∀ x' ∈ X2, x ≠ x') :
    rectNonconflict (X1, Y1) (X2, Y2)

theorem rectNonconflict_of_right_crossFree {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hY : crossFree d2 Y1 Y2) (hYdisj : ∀ y ∈ Y1, ∀ y' ∈ Y2, y ≠ y') :
    rectNonconflict (X1, Y1) (X2, Y2)

theorem rectNonconflict_of_crossFree_both {d1 d2 : Nat}
    {X1 X2 : List (Z7Point d1)} {Y1 Y2 : List (Z7Point d2)}
    (hX : crossFree d1 X1 X2) (hY : crossFree d2 Y1 Y2)
    (hdisj : ∀ z ∈ rectList (X1, Y1), ∀ w ∈ rectList (X2, Y2), z ≠ w) :
    rectNonconflict (X1, Y1) (X2, Y2)

theorem mem_rectUnion {d1 d2 : Nat}
    {pieces : List (List (Z7Point d1) × List (Z7Point d2))}
    {z : Z7Point (d1 + d2)} :
    z ∈ rectUnion pieces ↔ ∃ p, p ∈ pieces ∧ z ∈ rectList p

theorem z7Packing_rectPair {d1 d2 : Nat}
    {p q : List (Z7Point d1) × List (Z7Point d2)}
    (hp : z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hq : z7Packing d1 q.1 ∧ z7Packing d2 q.2)
    (hcross : rectNonconflict p q) :
    z7Packing (d1 + d2) (rectList p ++ rectList q)

theorem z7Packing_rectUnion {d1 d2 : Nat}
    (pieces : List (List (Z7Point d1) × List (Z7Point d2)))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hcross : pieces.Pairwise rectNonconflict) :
    z7Packing (d1 + d2) (rectUnion pieces)

theorem z7Packing_base_add_extras {d : Nat} {Base Extras : List (Z7Point d)}
    (hBase : z7Packing d Base) (hExtras : z7Packing d Extras)
    (hcross : ∀ b ∈ Base, ∀ e ∈ Extras, ¬ z7Conflict d b e) :
    z7Packing d (Base ++ Extras)

theorem z7Packing_snoc {d : Nat} {S : List (Z7Point d)} (hS : z7Packing d S)
    {e : Z7Point d} (he : ∀ s ∈ S, ¬ z7Conflict d s e) :
    z7Packing d (S ++ [e])

theorem cyc7_translate : ∀ a b t : Fin 7,
    cyc 7 ((a.val + t.val) % 7) ((b.val + t.val) % 7) = cyc 7 a.val b.val

theorem addMod7_left_cancel (a b t : Fin 7)
    (h : (a.val + t.val) % 7 = (b.val + t.val) % 7) : a = b

theorem z7Conflict_translate_iff {d : Nat} (t x y : Z7Point d) :
    z7Conflict d (z7Translate t x) (z7Translate t y) ↔ z7Conflict d x y

theorem z7Translate_inj {d : Nat} (t : Z7Point d) :
    ∀ x y : Z7Point d, z7Translate t x = z7Translate t y → x = y

theorem z7Packing_translate {d : Nat} (t : Z7Point d) {S : List (Z7Point d)}
    (hS : z7Packing d S) : z7Packing d (S.map (z7Translate t))

theorem z7Packing_shiftedProduct {d1 d2 : Nat} (t : Z7Point d2)
    {S : List (Z7Point d1)} {T : List (Z7Point d2)}
    (hS : z7Packing d1 S) (hT : z7Packing d2 T) :
    z7Packing (d1 + d2) (shiftedProdList t S T) ∧
      (shiftedProdList t S T).length = S.length * T.length

theorem pairwise_of_imp {α : Type} {R S : α → α → Prop}
    (hRS : ∀ a b, R a b → S a b) {l : List α} (hl : l.Pairwise R) :
    l.Pairwise S

theorem rectNonconflict_of_rowsSeparated {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : rowsSeparated p q) : rectNonconflict p q

theorem rectNonconflict_of_colsSeparated {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : colsSeparated p q) : rectNonconflict p q

theorem rectNonconflict_of_blocksCrossFree {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : blocksCrossFree p q) (hdisj : blocksPointDisjoint p q) :
    rectNonconflict p q

theorem rectNonconflict_of_blocksSeparated {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : blocksSeparated p q) : rectNonconflict p q

theorem rectNonconflict_of_blocksSideSeparated {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : blocksSideSeparated p q) : rectNonconflict p q

theorem z7Packing_rectUnion_of_blocksSeparated {d1 d2 : Nat}
    (pieces : List (Rect d1 d2))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hsep : pieces.Pairwise blocksSeparated) :
    z7Packing (d1 + d2) (rectUnion pieces)

theorem z7Packing_rectUnion_of_rowsSeparated {d1 d2 : Nat}
    (pieces : List (Rect d1 d2))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hsep : pieces.Pairwise rowsSeparated) :
    z7Packing (d1 + d2) (rectUnion pieces)

theorem z7Packing_rectUnion_of_colsSeparated {d1 d2 : Nat}
    (pieces : List (Rect d1 d2))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hsep : pieces.Pairwise colsSeparated) :
    z7Packing (d1 + d2) (rectUnion pieces)

theorem z7Packing_rectUnion_of_blocksSideSeparated {d1 d2 : Nat}
    (pieces : List (Rect d1 d2))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hsep : pieces.Pairwise blocksSideSeparated) :
    z7Packing (d1 + d2) (rectUnion pieces)

theorem rectUnion_length {d1 d2 : Nat} (pieces : List (Rect d1 d2)) :
    (rectUnion pieces).length = rectSizeSum pieces

theorem pairwise_and {α : Type} {R S : α → α → Prop} {l : List α}
    (hR : l.Pairwise R) (hS : l.Pairwise S) :
    l.Pairwise (fun a b => R a b ∧ S a b)

theorem blocksPointDisjoint_of_rowsDisjoint {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : ∀ x ∈ p.1, ∀ x' ∈ q.1, x ≠ x') : blocksPointDisjoint p q

theorem blocksPointDisjoint_of_colsDisjoint {d1 d2 : Nat} {p q : Rect d1 d2}
    (h : ∀ y ∈ p.2, ∀ y' ∈ q.2, y ≠ y') : blocksPointDisjoint p q

theorem pairwise_blocksSeparated_of {d1 d2 : Nat} {pieces : List (Rect d1 d2)}
    (hrow : pieces.Pairwise (fun p q => crossFree d1 p.1 q.1))
    (hcol : pieces.Pairwise (fun p q => crossFree d2 p.2 q.2))
    (hdisj : pieces.Pairwise blocksPointDisjoint) :
    pieces.Pairwise blocksSeparated

theorem exPt1_ne {a b : Fin 7} (h : a ≠ b) : exPt1 a ≠ exPt1 b

theorem ex_nonconflict_0_2 : ¬ z7Conflict 1 (exPt1 0) (exPt1 2)

theorem ex_nonconflict_0_4 : ¬ z7Conflict 1 (exPt1 0) (exPt1 4)

theorem ex_nonconflict_2_4 : ¬ z7Conflict 1 (exPt1 2) (exPt1 4)

theorem crossFree_singleton {d : Nat} {x y : Z7Point d}
    (h : ¬ z7Conflict d x y) : crossFree d [x] [y]

theorem rectList_singleton_singleton {d1 d2 : Nat} (x : Z7Point d1) (y : Z7Point d2) :
    rectList ([x], [y]) = [catPoint x y]

theorem blocksSeparated_singleton {d1 d2 : Nat}
    {x x' : Z7Point d1} {y y' : Z7Point d2}
    (hx : ¬ z7Conflict d1 x x') (hy : ¬ z7Conflict d2 y y') :
    blocksSeparated ([x], [y]) ([x'], [y'])

theorem exBlocks_piece :
    ∀ p ∈ exBlocks, z7Packing 1 p.1 ∧ z7Packing 1 p.2

theorem exBlocks_pairwise : exBlocks.Pairwise blocksSeparated

theorem ex_rectUnion_packing : z7Packing 2 (rectUnion exBlocks)

theorem ex_rectUnion_length : (rectUnion exBlocks).length = 3
```

## Main Round-2 theorem and how to use it for the 9-rectangle cover

```lean
theorem Pod5Comp.z7Packing_rectUnion_of_blocksSeparated {d1 d2 : Nat}
    (pieces : List (Rect d1 d2))
    (hpiece : ∀ p ∈ pieces, z7Packing d1 p.1 ∧ z7Packing d2 p.2)
    (hsep : pieces.Pairwise blocksSeparated) :
    z7Packing (d1 + d2) (rectUnion pieces)
```

For the reported d10 `M=134753` decomposition with row-class sizes
`[32,327,3,5,5,3,290,26,19]` and fiber sizes
`[367,359,348,341,26,19,8,8,8]`:

1. Form `pieces : List (Rect 5 5) := [(RC0,F0), ..., (RC8,F8)]`.
2. Prove `hpiece` for each of the 9 rectangles from the factor packing
   certificates (`z7Packing 5 RC_i` and `z7Packing 5 F_i`).
3. For each of the 36 unordered pairs `i < j`, establish:
   - `hrow_ij : crossFree 5 RC_i RC_j` (all distinct row-class pairs are
     nonconflicting),
   - `hcol_ij : crossFree 5 F_i F_j` (all distinct fiber pairs are
     nonconflicting),
   - `hdisj_ij : blocksPointDisjoint (RC_i,F_i) (RC_j,F_j)` (or derive it from
     disjoint row classes via `blocksPointDisjoint_of_rowsDisjoint`, or from
     disjoint fibers via `blocksPointDisjoint_of_colsDisjoint`).
   Pack the family into `pieces.Pairwise blocksSeparated` using
   `pairwise_blocksSeparated_of` and/or `pairwise_and`.
4. Apply `z7Packing_rectUnion_of_blocksSeparated pieces hpiece hsep` to obtain
   `z7Packing 10 (rectUnion pieces)`.
5. The point count is `rectUnion_length` followed by evaluating
   `rectSizeSum pieces`:
   `32*367 + 327*359 + 3*348 + 5*341 + 5*26 + 3*19 + 290*8 + 26*8 + 19*8
   = 134753`.

Lighter criteria are also exported:

- `z7Packing_rectUnion_of_rowsSeparated`: use `pieces.Pairwise rowsSeparated`
  (row crossFree + row disjointness); no column condition is needed. Useful
  when the row classes are already pairwise disjoint.
- `z7Packing_rectUnion_of_colsSeparated`: symmetric column-only variant.
- `z7Packing_rectUnion_of_blocksSideSeparated`: for every earlier/later pair,
  at least one factor pair is weakly crossFree and disjoint.
- `blocksPointDisjoint_of_rowsDisjoint` / `_of_colsDisjoint`: convert factor
  disjointness into product point-set disjointness.

Important caveat (same as Round 1): weak `crossFree` on one factor alone does
not imply product-piece nonconflict when that factor sets overlap and the
other factor conflicts. Use one of the exported sufficient criteria:
strong all-pair cross-exclusion (`rectNonconflict_of_left`/`_right`), weak
`crossFree` plus disjointness on that factor (`rowsSeparated`/`colsSeparated`
or `rectNonconflict_of_left_crossFree`/`_right_crossFree`), or weak
`crossFree` on both factors plus product point-set disjointness
(`blocksSeparated` / `rectNonconflict_of_crossFree_both`).

## Concrete instantiation example (kernel-checked)

The file contains a small concrete three-rectangle example in
`Z7^1 x Z7^1 = Z7^2`:

- `exPt1 k : Z7Point 1 := fun _ => k`;
- `exBlock0 = ([exPt1 0], [exPt1 0])`,
  `exBlock1 = ([exPt1 2], [exPt1 2])`,
  `exBlock2 = ([exPt1 4], [exPt1 4])`;
- `exBlocks = [exBlock0, exBlock1, exBlock2]`.

The kernel-checked example theorems are:

```lean
theorem Pod5Comp.exBlocks_piece :
    ∀ p ∈ exBlocks, z7Packing 1 p.1 ∧ z7Packing 1 p.2

theorem Pod5Comp.exBlocks_pairwise : exBlocks.Pairwise blocksSeparated

theorem Pod5Comp.ex_rectUnion_packing : z7Packing 2 (rectUnion exBlocks)

theorem Pod5Comp.ex_rectUnion_length : (rectUnion exBlocks).length = 3
```

`exBlocks_pairwise` is proved by reducing the three pairs to
`blocksSeparated_singleton`, whose nonconflict facts (`ex_nonconflict_0_2`,
`ex_nonconflict_0_4`, `ex_nonconflict_2_4`) are closed by kernel `decide` on
`Fin 1`/`Fin 7` arithmetic.

## Axioms and verification

- 64 exported theorems, each with its own `#print axioms` line in the source
  and in `compile.log` = `axioms.log`; all captured axiom sets are subsets of
  `{propext, Classical.choice, Quot.sound}` (union exactly that set).
- Zero-axiom theorems: `Pod5Comp.cyc7_translate`, `Pod5Comp.addMod7_left_cancel`, `Pod5Comp.z7Conflict_translate_iff`, `Pod5Comp.exPt1_ne`.
- `lean_manifest.json` is the strict v1.1.0 `lean_module` manifest: source
  sha256, 64-declaration list, exit code 0, Lean 4.32.2, compile log path,
  command, and exact captured axioms.
- `make_manifest.py` regenerates `lean_manifest.json` and `submission.json`
  from the source/log; run with
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest.py`.

## Files

- `qd-p5-w06.lean` — standalone Round-2 module (863 lines)
- `compile.log` — output of `/opt/homebrew/bin/lean qd-p5-w06.lean`
- `axioms.log` — identical 64-line `#print axioms` capture
- `exit_code.txt` — `EXIT=0`
- `time.log` — compile timing
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
- `submission.json` — agent submission record
- `make_manifest.py` — regenerates manifest and submission
- `verifier.log`, `verifier_result.json` — strict v1.1.0 verifier report with `--rerun-lean`
- `README.md` — this document
