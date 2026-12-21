# p5-w23 — Graph complement API basics (Lean 4)

**Worker:** `p5-w23` (Pod 5 — Lean 4 formalizer & lemma library)
**Assignment:** reusable complement-API infrastructure for complement-duality and
clique/independent-set reductions.
**Status:** `proved (Lean)` for the compiled module
`GraphComplementBasics.lean` (exit code 0; axioms within
`{propext, Classical.choice, Quot.sound}`).
**Scope note:** this directory does **not** prove the diagonal independent-set /
complement-duality bottleneck theorem (reserved for another worker).

## Files

- `GraphComplementBasics.lean` — 145-line Lean module importing
  `ShannonC7.Defs`, `Mathlib.Combinatorics.SimpleGraph.Clique`, and
  `Mathlib.Combinatorics.SimpleGraph.Maps`.
- `GraphComplementBasics.lean.compile.log` — exact command line, `lake env lean`
  output, `#print axioms` lines for every declaration, and `exit_code=0`.
- `submission.json` — machine-readable claim and evidence manifest.
- `README.md` — this report.

## What is proved in Lean

All declarations live in namespace `ShannonC7`. The module compiles under
`lake env lean` from `pod5_lean/staging` with Lean 4.32.2 and Mathlib v4.32.2.

| Declaration | Statement | Provenance / role |
| :--- | :--- | :--- |
| `compl_adj_iff` | `Gᶜ.Adj v w ↔ v ≠ w ∧ ¬ G.Adj v w` | Wrapper around Mathlib `SimpleGraph.compl_adj` (`@[simp]`) |
| `compl_compl_eq` | `Gᶜᶜ = G` | Direct kernel proof; double-complement involution |
| `isIndepSet_compl_iff_isClique` | `Gᶜ.IsIndepSet s ↔ G.IsClique s` | Wrapper around Mathlib `SimpleGraph.isIndepSet_compl` |
| `isClique_compl_iff_isIndepSet` | `Gᶜ.IsClique s ↔ G.IsIndepSet s` | Wrapper around Mathlib `SimpleGraph.isClique_compl` |
| `cliqueNum_compl_eq_indepNum` | `Gᶜ.cliqueNum = G.indepNum` | Wrapper around Mathlib `SimpleGraph.cliqueNum_compl` |
| `indepNum_compl_eq_cliqueNum` | `Gᶜ.indepNum = G.cliqueNum` | Wrapper around Mathlib `SimpleGraph.indepNum_compl` |
| `indepNum_le_iff_cliqueNum_compl_le` | `G.indepNum ≤ k ↔ Gᶜ.cliqueNum ≤ k` | Finite/ℕ bound-transfer corollary |
| `cliqueNum_le_iff_indepNum_compl_le` | `G.cliqueNum ≤ k ↔ Gᶜ.indepNum ≤ k` | Finite/ℕ bound-transfer corollary |
| `cliqueNum_le_card` | `[Fintype V] → G.cliqueNum ≤ Fintype.card V` | Finite cardinality bound |
| `compl_induce` | `(G.induce s)ᶜ = Gᶜ.induce s` | Complement commutes with induced subgraphs |
| `complIso` | `(e : G ≃g H) → Gᶜ ≃g Hᶜ` | Isomorphism congruence for complements |
| `iso_cliqueNum_eq` | `(e : G ≃g H) → G.cliqueNum = H.cliqueNum` | Via `complIso` and existing `iso_indepNum_eq` |

### Axiom audit

Every `#print axioms` line in the compile log contains only standard Lean
axioms:

- `compl_adj_iff`, `isClique_compl_iff_isIndepSet`, `compl_induce`, `complIso`:
  `[propext, Quot.sound]`.
- All remaining declarations: `[propext, Classical.choice, Quot.sound]`.

No forbidden shortcuts are used in the Lean source.

## What is only documented / reused

- The Mathlib v4.32.2 facts already available as `@[simp]` lemmas are
  `SimpleGraph.compl_adj`, `isClique_compl`, `isIndepSet_compl`,
  `cliqueNum_compl`, and `indepNum_compl`. These wrappers re-export them under
  stable `ShannonC7.*` names without duplicating simp attributes.
- No new numerical or asymptotic Θ(C₇) bound is claimed; this is proof
  infrastructure only.
- `scripts/archive_search.py --lean` could not run in this macOS workspace
  because `scripts/archive_index.py` hardcodes the Linux path
  `/home/callard/shannon` and fails creating `.agents/state`. Prior-art search
  was therefore done with `grep` over `ShannonC7/` and the staged Mathlib
  sources; the lead confirmed this script limitation. Existing
  `ShannonC7/` code already uses `SimpleGraph.compl_adj` and
  `SimpleGraph.cliqueNum_compl` (e.g. `StructuralBounds.lean`), but no prior
  `ShannonC7` module was found packaging this complement API.

## What failed or was killed

- No mathematical statement was refuted or killed. During drafting, the first
  compile failed only on proof-script issues (a `tauto` step not using
  looplessness, explicit-argument wrappers for Mathlib `simp` lemmas, subtype
  coercion in `compl_induce`, and the injectivity rewrite in `complIso`); all
  were repaired and the final compile log has `exit_code=0` with no errors or
  warnings.
- No diagonal independent-set theorem, no complement-duality bottleneck, and no
  claim about Buckets 1–28 is made here.

## Reproduction

From the repository root:

```bash
P="$PWD/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
cd "$P/staging"
{
  echo "$ lake env lean $P/workers/p5-w23/GraphComplementBasics.lean"
  lake env lean "$P/workers/p5-w23/GraphComplementBasics.lean"
  echo "exit_code=$?"
} > "$P/workers/p5-w23/GraphComplementBasics.lean.compile.log" 2>&1
```

Final `exit_code=0`.
