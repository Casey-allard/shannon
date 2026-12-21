# p5-w09 — StrongProductAlgebra

**Worker:** `p5-w09` (Pod 5, Lean 4 formalizer & lemma library)
**Status:** `proved (Lean)` — `StrongProductAlgebra.lean` compiles with `exit_code=0`,
zero `sorry`/`admit`/`native_decide`/custom axioms, and every named declaration's
`#print axioms` output is a subset of `{propext, Classical.choice, Quot.sound}`.

## What was proved in Lean (genuinely new)

All declarations live in namespace `ShannonC7` and require only
`import ShannonC7.Defs`.

### Units for the strong product with an edgeless one-vertex graph

| Declaration | Statement | Axioms |
| :--- | :--- | :--- |
| `strongProdBotRightIso` | `G ⊠ (⊥ : SimpleGraph W) ≃g G` for any `[Subsingleton W] [Nonempty W]` | `propext, Classical.choice, Quot.sound` |
| `strongProdBotLeftIso` | `(⊥ : SimpleGraph V) ⊠ G ≃g G` for any `[Subsingleton V] [Nonempty V]` | `propext, Classical.choice, Quot.sound` |
| `strongProdPUnitLeft` | `(⊥ : SimpleGraph PUnit.{v+1}) ⊠ G ≃g G` | `propext, Classical.choice, Quot.sound` |
| `strongProdPUnitBotRight` | `G ⊠ (⊥ : SimpleGraph PUnit.{v+1}) ≃g G` | `propext, Classical.choice, Quot.sound` |

These generalize the unit from `PUnit` to an arbitrary nonempty subsingleton vertex
type (all such graphs are edgeless since an edgeless graph on a subsingleton has
no distinct vertices). `strongProdPUnitLeft` is the left unit that was missing
from `Fekete.lean`; `strongProdPUnitBotRight` is the inverse orientation of
Fekete's `strongProdPUnitRight`.

### `@[simp]` adjacency normal forms

| Declaration | Statement | Axioms |
| :--- | :--- | :--- |
| `strongProd_bot_adj` | `[Subsingleton W] → (G ⊠ (⊥ : SimpleGraph W)).Adj x y ↔ G.Adj x.1 y.1` | `propext, Classical.choice, Quot.sound` |
| `strongProd_bot_adj_left` | `[Subsingleton V] → ((⊥ : SimpleGraph V) ⊠ G).Adj x y ↔ G.Adj x.2 y.2` | `propext, Classical.choice, Quot.sound` |

### Public graph-isomorphism congruence for `strongPowPi`

| Declaration | Statement | Axioms |
| :--- | :--- | :--- |
| `strongPowPiCongr` | `(e : G ≃g H) (d : ℕ) : strongPowPi G d ≃g strongPowPi H d` | `propext, Quot.sound` |
| `strongPowPiCongr_apply` | `strongPowPiCongr e d x = fun i => e (x i)` (`rfl`) | `propext, Quot.sound` |
| `strongPowPiCongr_symm_apply` | `(strongPowPiCongr e d).symm y = fun i => e.symm (y i)` (`rfl`) | `propext, Quot.sound` |

### Independence-number corollaries

| Declaration | Statement | Axioms |
| :--- | :--- | :--- |
| `indepNum_strongPowPi_congr` | `(strongPowPi G d).indepNum = (strongPowPi H d).indepNum` for `e : G ≃g H` | `propext, Classical.choice, Quot.sound` |
| `indepNum_strongProdBot_right` | `(G ⊠ (⊥ : SimpleGraph W)).indepNum = G.indepNum` | `propext, Classical.choice, Quot.sound` |
| `indepNum_strongProdBot_left` | `((⊥ : SimpleGraph V) ⊠ G).indepNum = G.indepNum` | `propext, Classical.choice, Quot.sound` |
| `indepNum_strongProdPUnit_left` | `((⊥ : SimpleGraph PUnit.{v+1}) ⊠ G).indepNum = G.indepNum` | `propext, Classical.choice, Quot.sound` |
| `indepNum_strongProdPUnit_botRight` | `(G ⊠ (⊥ : SimpleGraph PUnit.{v+1})).indepNum = G.indepNum` | `propext, Classical.choice, Quot.sound` |

The full `#print axioms` transcript is in `StrongProductAlgebra.lean.compile.log`.

## Prior art (already present; NOT claimed as new)

The original assignment asked for commutativity, associativity, and a unit
isomorphism. During the prior-art grep the lead corrected the target:
`ShannonC7/Fekete.lean` already contains

* `strongProdComm : G ⊠ H ≃g H ⊠ G`;
* `strongProdAssoc : (G ⊠ H) ⊠ K ≃g G ⊠ (H ⊠ K)`;
* `strongProdPUnitRight : G ≃g G ⊠ (⊥ : SimpleGraph PUnit.{v+1})`;
* `strongPowAddEquiv : strongPow G (m+n) ≃g strongPow G m ⊠ strongPow G n`.

`ShannonC7/Defs.lean` already contains

* `strongProdCongr` — functoriality of `⊠` in both graph arguments (so a separate
  `strongProdMapIso` is redundant);
* `strongPowCongr` — iso congruence for the nested `strongPow`;
* `strongPowEquivPi` — nested power ≃ textbook `strongPowPi`;
* `iso_indepNum_eq`, `isIndepSet_map_iso`.

`ShannonC7/Stage21Records.lean` contains a **private** `strongPowPiCongr21` with
the same content as the new public `strongPowPiCongr`; the latter promotes this
helper to public API (the lead explicitly listed it as an acceptable new piece).
`ShannonC7/LinearPrimeCayley.lean` contains `strongPowOneIso : strongPow G 1 ≃g G`.
Mathlib's `SimpleGraph.Iso.induce` already covers induced-subgraph transport, so
no new wrapper was added for that.

A grep over `ShannonC7/` found no other `strongProdPUnitLeft`, `strongProdBot*Iso`,
`strongPowPiCongr` (public), or `strongProd_bot_adj*` declarations; the names in
this file do not occur elsewhere in the library.

## Prior-art search note

`scripts/archive_search.py "strong product associativity" --lean` was attempted as
instructed but is broken in this macOS workspace: `archive_index.py` tries to
create a lock under the hardcoded Linux path `/home/callard/shannon/.agents/state`
and raises `OSError: [Errno 45] Operation not supported`. Per the lead's
correction, the prior-art search was done with the `grep` tool over `ShannonC7/`
(plus reading `Fekete.lean`, `Defs.lean`, `Stage21Records.lean`,
`Pow8Lower.lean`, `LayeredSubstLower.lean`, `LinearPrimeCayley.lean`, and the
Mathlib `SimpleGraph` sources).

## Failed / deliberately not attempted stronger forms

* **No unit isomorphism for arbitrary edgeless `W`.** `G ⊠ (⊥ : SimpleGraph W) ≃g G`
  is false unless `W` is a subsingleton: for `W = Bool` the product doubles every
  fibre of `G`, e.g. `α(G ⊠ ⊥₂) = 2 α(G)` for finite `G`, so the strong product
  with an arbitrary edgeless graph is not a unit. The general unit is therefore
  stated for `[Subsingleton W] [Nonempty W]` (with `PUnit` specializations).
* **No re-proof of commutativity/associativity.** Those already exist in
  `Fekete.lean` and are cited above rather than duplicated.
* **No new induced-subgraph transport.** Already provided by Mathlib
  `SimpleGraph.Iso.induce`.

## Compilation

From `pod5_lean/staging` (Mathlib v4.32.2 cache and `ShannonC7.Defs` olean ready):

```
$ lake env lean .../workers/p5-w09/StrongProductAlgebra.lean
exit_code=0
```

Exact command, compiler output (all `#print axioms` lines), and `exit_code=0` are
saved in `StrongProductAlgebra.lean.compile.log`. The module emits no errors and
no warnings.

## Files

* `StrongProductAlgebra.lean` — new Lean module (namespace `ShannonC7`).
* `StrongProductAlgebra.lean.compile.log` — exact compile log, `exit_code=0`.
* `submission.json` — machine-readable summary.
* `README.md` — this file.
