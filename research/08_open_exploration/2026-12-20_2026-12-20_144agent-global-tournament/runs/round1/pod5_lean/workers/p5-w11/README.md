# p5-w11 — Independence-number and Shannon-capacity antitone monotonicity (Lean 4)

**Status:** `proved (Lean)` · **Candidate:** no · **Gate:** not applicable (lemma library, not a Species 1/2 candidate)

## What is proved in Lean

File: `IndependenceMonotonicity.lean` (129 lines), imports only `ShannonC7.Defs` and `Mathlib`,
compiled with `lake env lean` in `pod5_lean/staging` (Mathlib v4.32.2 olean cache),
`exit_code=0`, zero warnings, no `sorry`/`admit`/custom `axiom`/`native_decide`/`partial`/`unsafe`.

All results are in namespace `ShannonC7`.

1. **`indepNum_anti_mono`**
   ```lean
   theorem indepNum_anti_mono {V : Type u} [Fintype V] {G H : SimpleGraph V}
       (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) :
       H.indepNum ≤ G.indepNum
   ```
   Every `H`-independent set is `G`-independent; taking a maximum `H`-independent set
   and applying `SimpleGraph.IsIndepSet.card_le_indepNum` gives `α(H) ≤ α(G)`.

2. **`strongPow_anti_mono`**
   ```lean
   theorem strongPow_anti_mono {V : Type u} {G H : SimpleGraph V}
       (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) :
       ∀ (d : ℕ) (x y : StrongPowV V d),
         (strongPow G d).Adj x y → (strongPow H d).Adj x y
   ```
   Induction on `d`, with `d = 0` trivial (`strongPow G 0 = ⊥`) and the successor case
   unfolding `strongPow _ (d+1) = _ ⊠ strongPow _ d` via `strongProd_adj` on the
   nested vertex type `StrongPowV V (d+1) = V × StrongPowV V d`.

3. **`shannonCapacity_anti_mono`**
   ```lean
   theorem shannonCapacity_anti_mono {V : Type u} [Fintype V] {G H : SimpleGraph V}
       (hGH : ∀ x y : V, G.Adj x y → H.Adj x y) :
       shannonCapacity H ≤ shannonCapacity G
   ```
   Uses `shannonCapacity_le H (shannonCapacity_nonneg G)`, the pointwise inequality of
   `α(H^⊠d) ≤ α(G^⊠d)` from (1)+(2), and the fact that
   `α(G^⊠d)^(1/d) ≤ shannonCapacity G` (membership in `shannonSet G`, then
   `Real.rpow_inv_le_iff_of_pos`).

Additional proved lemmas (same file):

4. **`strongPow_indepNum_anti_mono`** — `∀ d, (strongPow H d).indepNum ≤ (strongPow G d).indepNum`.
5. **`strongPowPi_anti_mono`** — edge monotonicity for the textbook `Fin d → V` strong power.
6. **`strongPowPi_indepNum_anti_mono`** — `∀ d, (strongPowPi H d).indepNum ≤ (strongPowPi G d).indepNum`.
7. **`shannonCapacity_anti_mono_of_indepNum_le`** — reduction from the weaker
   finite-power hypothesis `∀ d, (strongPow H d).indepNum ≤ (strongPow G d).indepNum`
   to `shannonCapacity H ≤ shannonCapacity G` (no edge-level hypothesis needed).

`#print axioms` (also recorded in `IndependenceMonotonicity.lean.compile.log`):
- `indepNum_anti_mono`, `strongPow_anti_mono`, `strongPow_indepNum_anti_mono`,
  `strongPowPi_indepNum_anti_mono`, `shannonCapacity_anti_mono_of_indepNum_le`,
  `shannonCapacity_anti_mono`: `[propext, Classical.choice, Quot.sound]`;
- `strongPowPi_anti_mono`: `[propext]`.

## Evidence and reproduction

- `IndependenceMonotonicity.lean.compile.log` — exact command, compiler output,
  `#print axioms` lines, `exit_code=0`.
- Command (from `pod5_lean/staging`):
  `lake env lean ../workers/p5-w11/IndependenceMonotonicity.lean`
- SHA-256 of `IndependenceMonotonicity.lean`:
  `94a82852fb4523b274867b3b22a2b5684248e5336c40eaa46f96591d8ffb63e4`.

## Prior-art check (before drafting)

- `grep` over `ShannonC7/` for `indepNum`, `shannonCapacity`, `mono`, `map_adj`:
  - `ShannonC7.Defs` supplies `strongPow`, `StrongPowV`, `strongPowPi`,
    `strongPow_indepNum_eq_pi`, `shannonSet`, `shannonCapacity`, `shannonCapacity_le`,
    `shannonCapacity_nonneg`, `shannonSet_bddAbove`, `indepNum_mul_le`.
  - `ShannonC7.StructuralBounds.shannonCapacity_mono_cohom` (line 1519) already proves
    `shannonCapacity G ≤ shannonCapacity H` from a graph homomorphism `Gᶜ →g Hᶜ`.
  - No declaration named `indepNum_anti_mono`, `strongPow_anti_mono`,
    `strongPowPi_anti_mono`, or `shannonCapacity_anti_mono` exists in `ShannonC7/`.
- `scripts/archive_search.py "shannon capacity monotone subgraph" --lean` was run but
  is broken in this macOS workspace: `archive_index.py` hardcodes
  `REPO_ROOT = /home/callard/shannon` and fails with
  `OSError: [Errno 45] Operation not supported: '/System/Volumes/Data/home/callard'`.
  Lead confirmed this is a known environment breakage; `grep` over `ShannonC7/` was used
  instead.

**Novelty note (honest):** `shannonCapacity_anti_mono` as a mathematical statement is the
same-vertex-type, identity-homomorphism specialization of the existing
`shannonCapacity_mono_cohom` (take `f = RelHom.id` on `Hᶜ →g Gᶜ` when `G ≤ H`). Its value
is a self-contained, direct proof importing only `ShannonC7.Defs`, together with the
new edge-level `strongPow_anti_mono` and the finite-power reduction
`shannonCapacity_anti_mono_of_indepNum_le`. No claim is made that this moves the
`Θ(C₇)` corridor; it is a reusable reduction lemma.

## What is only documented / not proved here

- Nothing numerical; no gate result and no candidate manifest are produced
  (`is_candidate=false`, `gate_passed=false`).
- The archive-search prior-art query could not run (environment path failure); the grep
  results above are the prior-art evidence actually used.

## What failed or was killed

- Nothing mathematical failed: the module compiled on the first draft; the only edit was
  replacing a `simpa` (flagged by a linter warning) with `exact hxy` in the `d = 0` case.
- No `sorry`, no `admit`, no custom axioms, no closed buckets invoked.
