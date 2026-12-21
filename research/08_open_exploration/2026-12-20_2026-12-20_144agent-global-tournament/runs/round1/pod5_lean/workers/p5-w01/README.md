# p5-w01 — core Defs API smoke lemmas + module inventory

Worker: `p5-w01` (Pod 5: Lean 4 formalizer & lemma library).
Scope: core definitions + build engine. No Θ(C₇) mechanism is proposed.

## Deliverables

- `DefsSmoke.lean` — new standalone Lean module importing only `ShannonC7.Defs`.
- `DefsSmoke.lean.compile.log` — exact `lake env lean` output, `exit_code=0`, with
  `#print axioms` for every theorem.
- `inventory.json` — schema-conformant inventory of `ShannonC7.Defs`,
  `ShannonC7.Fekete`, `ShannonC7.CycleC7`, and `ShannonC7.Decimal` (all public
  definitions/theorems/instances, exact signatures, reusable notes, build weight).
- `submission.json` — machine-readable evidence record.
- `README.md` — this file.

## Proved in Lean (`status: proved (Lean)`)

All theorems are in the worker-local namespace `ShannonC7.Pod5W01` so they do
not collide with the read-only `ShannonC7/` library. They are new statements
about the exported `ShannonC7.Defs` API:

1. `strongProd_adj_iff_of_fst_adj` — for `G.Adj u₁ u₂`,
   `(G ⊠ H).Adj (u₁,v₁) (u₂,v₂) ↔ v₁ = v₂ ∨ H.Adj v₁ v₂`.
2. `strongProd_adj_iff_of_snd_adj` — for `H.Adj v₁ v₂`,
   `(G ⊠ H).Adj (u₁,v₁) (u₂,v₂) ↔ u₁ = u₂ ∨ G.Adj u₁ u₂`.
3. `strongProd_adj_of_fst_adj` — first-coordinate adjacency introduction rule.
4. `strongProd_adj_of_snd_adj` — second-coordinate adjacency introduction rule.
5. `strongProd_not_adj_iff` — non-adjacency characterization:
   `¬(G ⊠ H).Adj x y ↔ x = y ∨ (x.1 ≠ y.1 ∧ ¬G.Adj x.1 y.1) ∨ (x.2 ≠ y.2 ∧ ¬H.Adj x.2 y.2)`.
6. `strongProd_isClique_product` — if `s` is a clique of `G` and `t` is a
   clique of `H`, then `s ×ˢ t` is a clique of `G ⊠ H`.
7. `strongProd_isIndepSet_fst_slice` — if `s` is independent in `G`, then
   `s ×ˢ {v}` is independent in `G ⊠ H` for every fixed `v : W`.

Compile evidence (full log in `DefsSmoke.lean.compile.log`):

```text
$ lake env lean .../workers/p5-w01/DefsSmoke.lean
'ShannonC7.Pod5W01.strongProd_adj_iff_of_fst_adj' depends on axioms: [propext]
'ShannonC7.Pod5W01.strongProd_adj_iff_of_snd_adj' depends on axioms: [propext]
'ShannonC7.Pod5W01.strongProd_adj_of_fst_adj' depends on axioms: [propext]
'ShannonC7.Pod5W01.strongProd_adj_of_snd_adj' depends on axioms: [propext]
'ShannonC7.Pod5W01.strongProd_not_adj_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'ShannonC7.Pod5W01.strongProd_isClique_product' depends on axioms: [propext, Classical.choice, Quot.sound]
'ShannonC7.Pod5W01.strongProd_isIndepSet_fst_slice' depends on axioms: [propext]
exit_code=0
```

Only the standard kernel axioms `propext`, `Classical.choice`, `Quot.sound`
appear; there is no `sorry`, `admit`, custom axiom, `native_decide`, or
metaprogramming. The first two compile attempts had tactic/elaboration errors (a wrong
`Set.Pairwise` argument order, an unused simp argument, and a projection
rewrite); these were fixed and the final compile is warning-free with
`exit_code=0`.

## Inventory only (documentation, not new proofs)

`inventory.json` documents all public declarations of the four assigned modules:

| Module | Lines | def | theorem | instance | Role |
|---|---:|---:|---:|---:|---|
| `ShannonC7.Defs` | 345 | 9 | 19 | 6 | Strong product `⊠`, nested `strongPow`, textbook `strongPowPi`, canonical iso, independence-number supermultiplicativity/cardinality bounds, `shannonSet`, `shannonCapacity`, lower/upper bound entry points. |
| `ShannonC7.Fekete` | 157 | 4 | 4 | 0 | Product commutativity/associativity/PUnit unit, additive splitting `strongPowAddEquiv`, supermultiplicativity, positivity, Fekete limit `shannonCapacity_tendsto`. |
| `ShannonC7.CycleC7` | 143 | 4 | 4 | 2 | Computable `C7` on `ZMod 7`, isos to `cycleGraph 7` and `circulantGraph {1}`, slice double-count bound `2 * (C7 ⊠ H).indepNum ≤ 7 * H.indepNum`, `C5`. |
| `ShannonC7.Decimal` | 63 | 0 | 5 | 0 | Pure-kernel integer-power bridge from `num^d ≤ den^d * N` to certified rational lower bounds on `shannonCapacity`; `nat_pow_le_of_ble`. |

These entries are documentation of existing compiled declarations, not new
results from this worker. Build weight notes from the lead's staging log:
Mathlib v4.32.2 cache ready; `Built ShannonC7.Defs (20s)` and
`Built ShannonC7.CycleC7 (19s)`. `Defs.lean` is the minimal-dependency import
for new strong-product lemmas; `Fekete.lean` adds analysis/topology imports;
`Decimal.lean` pulls `CycleC7`.

## Duplicate / prior-art checks

- `grep` over `ShannonC7/` found no declarations named
  `strongProd_adj_iff_of_fst_adj`, `strongProd_adj_iff_of_snd_adj`,
  `strongProd_adj_of_fst_adj`, `strongProd_adj_of_snd_adj`,
  `strongProd_not_adj_iff`, `strongProd_isClique_product`, or
  `strongProd_isIndepSet_fst_slice`.
- Existing related results deliberately **not** duplicated:
  - `ShannonC7.eq_or_strongProd_adj` (Defs) and its restatement
    `ShannonC7.strongProd_close_iff` (`TandonLower.lean`);
  - product-of-independent-sets lemmas `ShannonC7.strongProd_isIndepSet_product`
    (`Pow8Lower.lean`) and `ShannonC7.isIndepSet_strongProd`
    (`LayeredSubstLower.lean`);
  - strong-product commutativity isomorphism `ShannonC7.strongProdComm`
    (`Fekete.lean`), so no `strongProd_swap` theorem was added.
- `scripts/archive_search.py` fails in this macOS workspace because it hardcodes
  `/home/callard/shannon` (confirmed by the pod lead). As a fallback, read-only
  FTS5 queries were run directly against the local `memory/ARCHIVE_INDEX.sqlite`
  for `strongProd_isClique`, `strongProd_adj_of`, `strongProd_not_adj`,
  `strongProd_adj_iff` (no hits) and for `strongProd_isIndepSet_product`,
  `isIndepSet_strongProd`, `strongProd_adj` (only the pre-existing results
  listed above). This tool limitation is also noted in `inventory.json`.

## Failed / killed

No mathematical claim was killed: this worker proposed no Θ(C₇) upper-bound
mechanism or candidate, so nothing enters the candidate pool or the 60-second
gate (`is_candidate=false`, `gate_passed=false`). The closed-bucket check is
empty (`closest_buckets: []`): no closed-bucket mechanism is proposed, and the
only Lean content is elementary strong-product infrastructure.
