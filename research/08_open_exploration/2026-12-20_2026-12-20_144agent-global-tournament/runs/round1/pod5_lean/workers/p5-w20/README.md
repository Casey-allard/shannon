# p5-w20 — Self-contained finite Haemers rank bound (Lean 4)

**Worker:** `p5-w20` (Pod 5, Lean 4 formalizer & lemma library)
**Status:** `proved (Lean)`
**Artifact:** `HaemersFiniteBound.lean` (compiled in `pod5_lean/staging` with Mathlib v4.32.2, `exit_code=0`)

## What is proved in Lean

`HaemersFiniteBound.lean` imports only `Mathlib` and is self-contained. Let
`G : SimpleGraph V` be a finite simple graph, `K` a field, and
`M : Matrix V V K`. Define `IsFittingMatrix G M` as:

- `∀ i, M i i ≠ 0` (all diagonal entries nonzero);
- `∀ i j, i ≠ j → ¬ G.Adj i j → M i j = 0` (entries vanish between distinct
  non-adjacent vertices; no symmetry or Hermiticity is assumed).

The module proves:

| Declaration | Statement |
|---|---|
| `HaemersFiniteBound.principal_submatrix_eq_diagonal` (L42) | For `s : Finset V` with `G.IsIndepSet (s : Set V)`, the principal submatrix of `M` on `s` equals `Matrix.diagonal (fun i : {x // x ∈ s} => M i.1 i.1)` (needs `[DecidableEq V]` only to state `Matrix.diagonal`). |
| `HaemersFiniteBound.rank_principal_submatrix_eq_card` (L57) | That principal submatrix has rank exactly `s.card`. |
| `HaemersFiniteBound.card_le_rank_of_fitting` (L70) | Every independent set `s` of `G` satisfies `s.card ≤ M.rank`. |
| `HaemersFiniteBound.indepNum_le_rank_of_fitting` (L82) | `G.indepNum ≤ M.rank`. |
| `HaemersFiniteBound.rank_kronecker_le` (L116) | `(M ⊗ₖ N).rank ≤ M.rank * N.rank` over any field. |
| `HaemersFiniteBound.IsFittingMatrix.kronecker` (L164) | If `M` fits `G` and `N` fits `H`, then `M ⊗ₖ N` fits the strong product `G ⊠ H` (defined locally on `V × W`). |
| `HaemersFiniteBound.indepNum_strongProd_le_rank_mul` (L186) | `(G ⊠ H).indepNum ≤ M.rank * N.rank` for fitting `M`, `N`. |

The rank proof is the standard Haemers argument: on an independent set the
principal submatrix is diagonal with nonzero diagonal entries, hence full rank
equal to `s.card`; rank does not increase under taking submatrices
(`Matrix.rank_submatrix_le`).

**Axioms.** The compile log (`HaemersFiniteBound.lean.compile.log`) contains
`#print axioms` for all seven named theorems. Each depends only on
`{propext, Classical.choice, Quot.sound}` (the first on `{propext, Quot.sound}`).
No `sorry`, `admit`, custom axiom, `native_decide`, `partial`, `unsafe`, or
metaprogramming is used. `exit_code=0`.

## Relation to existing repository module (prior art — not novel)

The read-only module `ShannonC7/Haemers.lean` already formalizes the same
finite rank bound and its Shannon-capacity consequence, including:
`ShannonC7.IsFittingMatrix`, `ShannonC7.card_le_rank_of_fitting`,
`ShannonC7.indepNum_le_rank_of_fitting`, `ShannonC7.rank_kronecker_le`,
`ShannonC7.IsFittingMatrix.kronecker`, `ShannonC7.kroneckerPow_isFittingMatrix`,
`ShannonC7.rank_kroneckerPow_le`, `ShannonC7.shannonCapacity_le_haemers_rank`,
and `ShannonC7.haemers_minrank_c7_ge_four`.

This worker's `HaemersFiniteBound.lean` is **not a new theorem and not a new
theta(C7) bound**: it is a lightweight, Mathlib-only, self-contained reproof and
finite packaging of that rank-bound core (useful as standalone rank-bound
infrastructure without importing the ShannonC7 library). `ShannonC7/Haemers.lean`
was read, not modified, and was not imported or compiled here; the lead noted it
was not compiled in staging. No novelty over the repository is claimed.

## Prior-art search / environment notes

- `scripts/archive_search.py --lean` was attempted as required, but it is broken
  in this macOS workspace because it hardcodes `/home/callard/shannon` paths and
  fails trying to create `/home/callard/shannon/.agents/state`.
- Instead, prior Lean declarations were searched with `grep` over `ShannonC7/`
  for `haemers`, `rank`, `minrank`, `Matrix`, `finrank`, `Fitting`; this found
  `ShannonC7/Haemers.lean`, `ShannonC7/MinrankLower.lean`,
  `ShannonC7/HigherOrderPartitionRank.lean`, `ShannonC7/StructuralBounds.lean`,
  etc. as described above.

## What is NOT claimed

- No new upper bound on `Theta(C7)`, no improvement over `vartheta(C7)` or over
  `Haemers` rank bounds; Bucket 2/16/28 closures (fractional Haemers = 7/2, etc.)
  are untouched.
- No candidate/gate claim (`is_candidate=false`, `gate_passed=false`).
- Only the finite rank bound and the finite strong-product/Kronecker packaging
  are compiled here.

## Compile evidence

Run from `runs/round1/pod5_lean/staging` (cache already prepared by lead):

```bash
P="$PWD/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
cd "$P/staging"
{
  echo "$ lake env lean $P/workers/p5-w20/HaemersFiniteBound.lean"
  lake env lean "$P/workers/p5-w20/HaemersFiniteBound.lean"
  echo "exit_code=$?"
} > "$P/workers/p5-w20/HaemersFiniteBound.lean.compile.log" 2>&1
```

Result: `exit_code=0`, no errors/warnings; `#print axioms` output as recorded in
`HaemersFiniteBound.lean.compile.log`.

## Falsifier

The Lean kernel itself: compilation with `exit_code=0` and the `#print axioms`
lines showing only `{propext, Classical.choice, Quot.sound}` is the check; a
counterexample matrix/graph would contradict a checked theorem only if Lean's
kernel were unsound. Any occurrence of `sorryAx` or a nonstandard axiom in the
log would refute the claim.
