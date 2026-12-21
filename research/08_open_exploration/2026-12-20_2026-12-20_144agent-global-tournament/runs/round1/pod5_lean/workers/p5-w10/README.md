# p5-w10 — `StrongPowPiBasic.lean` (Pod 5, Lean 4 formalizer)

**Status:** `proved (Lean)` — machine-checked small structural theorems about the
existing textbook strong power `ShannonC7.strongPowPi` from `ShannonC7/Defs.lean`.
**Module:** `StrongPowPiBasic.lean` (imports only `ShannonC7.Defs`; Mathlib v4.32.2 via staging).
**Compile command:** `cd pod5_lean/staging && lake env lean .../workers/p5-w10/StrongPowPiBasic.lean`
**Exit code:** `0` (captured in `StrongPowPiBasic.lean.compile.log`; no warnings, no `sorry`).

## What is proved (new Lean declarations)

Let `V` be a type and `G : SimpleGraph V` (universes as in `Defs.lean`).

1. `ShannonC7.indepNum_bot_eq_card {α} [Fintype α] : (⊥ : SimpleGraph α).indepNum = Fintype.card α`
   — the edgeless graph's independence number is its vertex count.
2. `ShannonC7.strongPowPiZeroIndepNum (G : SimpleGraph V) : (strongPowPi G 0).indepNum = 1`
   — degree-zero strong power has independence number one. This is **unconditional in `V`**
   (no `[Nonempty V]` or `[Fintype V]` needed): `Fin 0 → V` is always a singleton, including
   when `V` is empty. The proof shows `strongPowPi G 0 = ⊥` and computes the card as `1`.
3. `ShannonC7.strongPowPiOneIso (G : SimpleGraph V) : strongPowPi G 1 ≃g G`
   — degree-one textbook strong power is graph-isomorphic to `G`.
   Corollary: `ShannonC7.strongPowPiOneIndepNum (G) : (strongPowPi G 1).indepNum = G.indepNum`.
4. `ShannonC7.strongPowPiSuccIso (G : SimpleGraph V) (d : ℕ) :
   strongPowPi G (d + 1) ≃g G ⊠ strongPowPi G d`
   — the general recursive/prefix step isomorphism (head `f 0` plus tail `Fin.tail f`,
   using Mathlib's `Fin.cons` / `Fin.tail` / `Fin.forall_fin_succ`).
   Right-handed form: `ShannonC7.strongPowPiSuccIsoRight (G) (d) :
   strongPowPi G (d + 1) ≃g strongPowPi G d ⊠ G`.
   Independence-number corollaries:
   `strongPowPiSuccIndepNum : (strongPowPi G (d + 1)).indepNum = (G ⊠ strongPowPi G d).indepNum`
   and `strongPowPiSuccIndepNumRight : (strongPowPi G (d + 1)).indepNum = (strongPowPi G d ⊠ G).indepNum`.
5. `ShannonC7.strongPowPiCongr {V W} {G : SimpleGraph V} {H : SimpleGraph W}
   (e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d`
   — graph-isomorphism congruence by coordinatewise application; adjacency transports
   coordinatewise. `@[simp] strongPowPiCongr_apply` records `strongPowPiCongr e d f = fun i => e (f i)`.
6. `ShannonC7.strongPowPiBotIndepNum {V} [Fintype V] (d : ℕ) :
   (strongPowPi (⊥ : SimpleGraph V) d).indepNum = (Fintype.card V) ^ d`
   — the edgeless-base stretch: all `|V|^d` tuples form an independent set.

Every public declaration above (and every named theorem) is followed by `#print axioms`
at the bottom of the module. The captured log shows only the standard kernel axioms
`[propext, Classical.choice, Quot.sound]` (the two `strongPowPiCongr*` declarations use
only `[propext, Quot.sound]`). There is **no** `sorry`, `admit`, custom `axiom`,
`native_decide`, `partial`, `unsafe`, `extern`, or metaprogramming trick in the file.

## Prior art / provenance (search record)

- Grepped `ShannonC7/` for `strongPowPi`, `strongPow`, `indepNum` before drafting.
- `ShannonC7/Defs.lean` already defines `strongPowPi`, `strongPow`, `strongProd`,
  `strongPowEquivPi`, `strongPowPi_adj`, `eq_or_strongPowPi_adj`,
  `instDecidableRelStrongPowPi`, `iso_indepNum_eq`, `strongPowProdCongr`, `strongPowCongr`,
  `indepNum_le_card`, `strongPow_indepNum_eq_pi`, `indepNum_mul_le`.
- `ShannonC7/Fekete.lean` already proves product commutativity/associativity/unit
  (`strongProdComm`, `strongProdAssoc`, `strongProdPUnitRight`), `strongPowAddEquiv`,
  `strongPowPi_indepNum_mul_le`, `strongPowPi_indepNum_pos`. Those are **not** claimed as new.
  The local product-swap inside `strongPowPiSuccIsoRight` is only the coordinate permutation
  used to derive the right-handed step from the prefix step; the general commutativity
  theorem remains `Fekete.strongProdComm`.
- `ShannonC7/Pow8Lower.lean` has the additive `strongPowPiAppendIso` and
  `ShannonC7/MinrankLower.lean` has the `C₇`-specific `strongPowPi2IsoProd`; this module
  neither imports nor duplicates them.
- `scripts/archive_search.py` could not run in this macOS workspace: the index helper
  hardcodes `/home/callard/shannon` and fails creating `/System/Volumes/Data/home/callard/...`
  (`OSError: [Errno 45] Operation not supported`). Per the pod lead's note, prior-art lookup
  used `grep` over `ShannonC7/` instead.

## What is *not* proved / not claimed

- This module proves no bound on `Θ(C₇)`, no new Shannon-capacity inequality and no
  statement that is a candidate for the 60-second gate. `is_candidate = false`,
  `gate_passed = false`.
- It does not prove new commutativity/associativity/unit laws (already in `Fekete.lean`).
- The optional base-edgeless stretch is proved; no further `d`-specific classification is claimed.

## Falsifier / reproduction

From `pod5_lean/staging/` run
`lake env lean ../workers/p5-w10/StrongPowPiBasic.lean` (with the Mathlib v4.32.2 cache and
`ShannonC7.Defs` olean present). Any non-zero exit, any `sorryAx`/`Lean.ofReduceBool`/custom
axiom in the `#print axioms` output would refute the claim. The literal command and output
are in `StrongPowPiBasic.lean.compile.log`.
