# qd-p5-w06 — Z7^d packing composition theorems (pure Lean 4.32.2)

## Deliverable

`qd-p5-w06.lean` is a standalone pure Lean 4.32.2 module importing only
`Init` and `Init.Omega`. It is a generic composition library for discrete
`Z_7^d` cyclic-`L_infinity` packings, intended for the d10 `M=134705`
five-rectangle certificate and new records. Namespace: `Pod5Comp`.

- Compile command (this directory): `/opt/homebrew/bin/lean qd-p5-w06.lean`
- Exit code: `0` (`exit_code.txt`); wall time ~3-5 s (`time.log`)
- `compile.log` and `axioms.log` contain the 38 `#print axioms` lines for all
  exported theorems. Every axiom set is a subset of
  `{propext, Classical.choice, Quot.sound}`; 3 theorems depend on no axioms
  (`cyc7_translate`, `addMod7_left_cancel`, `z7Conflict_translate_iff`),
  1 on `Quot.sound` only (`z7Translate_inj`), and the rest on allowed axioms.
- Zero `sorry`/`admit`/declared axioms/`native_decide`/`#eval`; static scan
  clean. Strict v1.1.0 manifest: `lean_manifest.json` (38 declarations,
  source sha256 `faa3ee901b8257f0213b48e4e7dcc2a44d8f784ec5cc854d7eb4b59791f0dfe7`).

## Point encoding and packing semantics

Same point representation as prior `Pod5Master.lean`: `Z7Point d = Fin d -> Fin 7`.
When both modules are imported, `Pod5Comp.Z7Point`, `Pod5Comp.z7Conflict`, and
`Pod5Comp.z7Packing` are definitionally equal to the `Pod5.*` versions (checked
by a temporary kernel bridge test, not shipped). A packing is a `Nodup` list
whose distinct pairs are nonconflicting; `z7Conflict d x y` is
closed-neighbourhood adjacency in `C_7^(strong d)` (cyclic coordinate
distance 0 or 1 in every coordinate). `z7Conflict d x x` always holds, so
universal cross-nonconflict hypotheses automatically exclude cross duplicates.

## Definitions (verbatim from `qd-p5-w06.lean`)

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

```

`prodList S T` enumerates the Cartesian product `S x T` as concatenated
points in `d1 + d2`; `rectList p = prodList p.1 p.2`; `rectUnion pieces`
flattens the mapped rectangle list; `rectNonconflict p q` says every point of
`rectList p` is nonconflicting with every point of `rectList q` (including
equal pairs, hence it also forces the two product pieces to be disjoint);
`crossFree d S T` is the weak factor-level predicate that compares only
distinct cross pairs; `z7Translate t x` adds `t` coordinatewise modulo 7;
`shiftedProdList t S T = prodList S (T.map (z7Translate t))`.

## Exact exported theorem signatures (verbatim, proof bodies omitted)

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
```

## Content by assignment item

1. **Product theorem** — `z7Packing_product` states
   `z7Packing d1 S -> z7Packing d2 T -> z7Packing (d1+d2) (prodList S T)`
   and `(prodList S T).length = S.length * T.length`. `z7Conflict_cat_iff`
   gives product conflict iff conflict in both factors for arbitrary factor
   pairs. `prodList_mem_iff` gives the membership characterization.
   `z7Packing_product` handles the same-first-factor-equal case `x = x'`
   through `hT.2` on the second factor, and the other case through `hS.2`.
2. **Union / append theorem** — `z7Packing_append` takes two packings plus
   `∀ s ∈ S, ∀ t ∈ T, ¬ z7Conflict d s t` and returns
   `z7Packing d (S ++ T)`. Since `z7Conflict d x x` holds, the universal cross
   hypothesis yields cross disjointness automatically. The variant
   `z7Packing_append_of_disjoint` takes explicit `hdisj` and cross exclusion
   only for distinct cross pairs.
3. **Rectangle-union / fiber criterion** — `z7Packing_rectPair` covers a
   concatenation of two product pieces; `z7Packing_rectUnion` covers any list
   `pieces` of rectangles `A_i x B_i`: if every factor is a packing and
   `pieces.Pairwise rectNonconflict`, then `rectUnion pieces` is a packing in
   `d1 + d2`. `mem_rectUnion` gives the membership characterization. A fiber
   family over a base list `A` is the special case
   `pieces = A.map (fun a => ([a], B a))`.
4. **Base + extras corollary** — `z7Packing_base_add_extras` appends checked
   `Extras` to a packing `Base`; `z7Packing_snoc` appends one checked point.
5. **Shifted product** — `z7Packing_shiftedProduct` gives packing and product
   length for `prodList S (T.map (z7Translate t))`, with translation preserving
   conflict and injectivity proved separately.

### Factor-level `crossFree` criteria for `rectNonconflict`

Five-rectangle cover
`pieces = [(H,H),(E,C1),(B0,E),(F,G),(Gp,F)]` with sizes
`H(363), E(4), C1(358), B0(358), F(4), G(9), Gp(9)` can be discharged without
enumerating all product point pairs by using:

- `rectNonconflict_of_left`: strong cross-exclusion on the first-factor sets,
  `∀ x ∈ X1, ∀ x' ∈ X2, ¬ z7Conflict d1 x x'`, suffices regardless of `Y1,Y2`.
- `rectNonconflict_of_right`: symmetric version using second-factor sets.
- `rectNonconflict_of_left_crossFree`: weak `crossFree d1 X1 X2` plus
  disjointness `∀ x ∈ X1, ∀ x' ∈ X2, x ≠ x'` suffices.
- `rectNonconflict_of_right_crossFree`: symmetric version on second factors.
- `rectNonconflict_of_crossFree_both`: weak `crossFree` on both factors plus
  disjointness of the product point sets suffices, even when factor sets
  overlap across pieces.
- `z7Nonconflict_of_crossFree_disjoint`: converts weak `crossFree` plus
  factor-set disjointness into full cross-nonconflict.

Important caveat for the weak `crossFree` predicate: weak cross-conflict-free
on only one factor is not sufficient if factor sets overlap and the other
factor conflicts. For example, in `d1 = d2 = 1`, `X1 = X2 = [0]`,
`Y1 = [0]`, `Y2 = [1]` makes `crossFree d1 X1 X2` vacuous yet `(0,0)` and
`(0,1)` conflict. The exported theorems avoid this gap: use the left/right
criteria with disjointness of that factor pair, or use the both-side criterion
with product point-set disjointness, or use the strong left/right versions.

### Direct recipe for the 5-rectangle d10 cover

1. Prove `hpiece : ∀ p ∈ pieces, z7Packing 5 p.1 ∧ z7Packing 5 p.2` for all
   five rectangles from the factor packing certificates.
2. For each of the 10 earlier/later pairs in `pieces`, prove
   `rectNonconflict p q`, typically by one call to
   `rectNonconflict_of_left_crossFree`, `rectNonconflict_of_right_crossFree`,
   `rectNonconflict_of_crossFree_both`, or `rectNonconflict_of_left/right`.
   Collect them into `hcross : pieces.Pairwise rectNonconflict`.
3. Apply `z7Packing_rectUnion pieces hpiece hcross`. Membership in the union
   is described by `mem_rectUnion`; each piece's points are `prodList p.1 p.2`
   (`rectList p`).

For the seed decomposition `S = (H x H) ∪ (E x C1) ∪ (B0 x E) ∪ (F x G) ∪ (Gp x F)`,
the expected element count is `363^2 + 4*358 + 358*4 + 4*9 + 9*4 = 134705`;
this is an arithmetic check of the reported cover, while the formal theorem
is generic and the concrete factor/cross obligations still need checking.

## Use pattern for the d10 M=134705 base + extras certificate

If a concrete d10 witness decomposes as `Base = prodList A B` (a Cartesian
product of two d5 packings of size 367) plus an `Extras` list of 16 points:

1. Prove `hA : z7Packing 5 A`, `hB : z7Packing 5 B`,
   `hE : z7Packing 10 Extras`.
2. Obtain `hBase : z7Packing 10 (prodList A B)` and length `367 * 367` from
   `z7Packing_product` and `prodList_length`.
3. Check `∀ b ∈ prodList A B, ∀ e ∈ Extras, ¬ z7Conflict 10 b e`.
4. Apply `z7Packing_base_add_extras hBase hE hcross`; length is
   `367*367 + 16 = 134705` via `List.length_append` and `prodList_length`.

The library is purely conditional: concrete membership, `Nodup`, and conflict
or cross checks for a numerical witness still need to be discharged by the
d10 worker (for example by a kernel checker or a `decide` certificate).

## Axioms and verification files

- 38 exported theorems, each with its own `#print axioms` line in the source
  and in `compile.log` = `axioms.log`; all captured axiom sets are subsets of
  `{propext, Classical.choice, Quot.sound}`.
- `lean_manifest.json` is the strict v1.1.0 `lean_module` manifest: source
  sha256, declaration list, exit code 0, Lean 4.32.2, compile log path,
  command, and exact captured axioms.
- `make_manifest.py` regenerates `lean_manifest.json` and `submission.json`
  from the source/log; run with
  `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest.py`.

## Files

- `qd-p5-w06.lean` — standalone module (574 lines)
- `compile.log` — output of `/opt/homebrew/bin/lean qd-p5-w06.lean`
- `axioms.log` — identical 38-line `#print axioms` capture
- `exit_code.txt` — `EXIT=0`
- `time.log` — compile timing
- `lean_manifest.json` — strict v1.1.0 `lean_module` manifest
- `submission.json` — agent submission record
- `verifier.log`, `verifier_result.json` — strict v1.1.0 verifier report with `--rerun-lean` (accepted, 0 failures)
- `make_manifest.py` — regenerates manifest and submission
- `README.md` — this document
