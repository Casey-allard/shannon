# p5-w06 — Universal barrier/inventory worker + 2×2 Schur-product determinant refinement

Pod 5 (Lean 4 formalizer & lemma library), Round 1. Worker: `p5-w06`.
Scope: read-only inventory of six `ShannonC7/` barrier/rank modules; one new
standalone Mathlib-only Lean module. No `ShannonC7/` file, lakefile, manifest,
or protected path was modified; no git commit/push; no subagents spawned.
Repo `scratch/` untouched; Python run with `-B -W error` and
`PYTHONDONTWRITEBYTECODE=1`; `CUDA_VISIBLE_DEVICES=""` exported.

## Files

| File | Content |
| :--- | :--- |
| `inventory.json` | Machine-readable inventory (schema from `ORCHESTRATION.md`) of the six modules |
| `SchurProduct2x2.lean` | New standalone Mathlib-only Lean 4 module (10 theorems) |
| `SchurProduct2x2.lean.compile.log` | Exact compile log (`exit_code=0`, 10 `#print axioms` lines) |
| `submission.json` | Machine-readable submission |
| `README.md` | This file |

## 1. What is proved in Lean (`SchurProduct2x2.lean`)

Namespace `ShannonC7.Schur2x2`; imports only Mathlib analysis/linear-algebra
modules (no `ShannonC7` import, so it compiled as soon as the Mathlib v4.32.2
olean cache was ready). Compile command and exact log:
`pod5_lean/staging$ lake env lean .../workers/p5-w06/SchurProduct2x2.lean` →
**exit_code = 0**, no errors, no warnings, and all ten `#print axioms` lines
show only `[propext, Classical.choice, Quot.sound]` (no `sorryAx`, no
`sorry`/`admit`/custom `axiom`/`native_decide`/`partial`).

### New results

1. `ShannonC7.Schur2x2.det_hadamard_two` — exact 2×2 Hadamard-determinant
   identity: for real symmetric (`IsHermitian`) 2×2 matrices `A, B`,
   ```
   (A ⊙ B).det = A.det * B.det + (B 0 1)^2 * A.det + (A 0 1)^2 * B.det
   ```
   (verified by `Matrix.det_fin_two`, symmetry of the off-diagonal, `ring`).
2. `ShannonC7.Schur2x2.det_mul_le_det_hadamard_two` — for 2×2
   positive-semidefinite real `A, B`:
   `A.det * B.det ≤ (A ⊙ B).det` (uses `Matrix.PosSemidef.det_nonneg` on both
   factors and the two nonnegative squared off-diagonal terms). A quantitative
   refinement of the Schur Product Theorem not found in staged Mathlib.
3. `ShannonC7.Schur2x2.det_mul_lt_det_hadamard_two` — strictness: if also
   `0 < A.det`, `0 < B.det`, and `A 0 1 ≠ 0 ∨ B 0 1 ≠ 0`, then
   `A.det * B.det < (A ⊙ B).det`.
4. `ShannonC7.Schur2x2.corr2` (def) — `corr2 r = !![1, r; r, 1]`, the 2×2
   correlation model of a Bucket-26-style orthonormal-representation Gram matrix.
   - `corr2_posSemidef` : `-1 ≤ r → r ≤ 1 → (corr2 r).PosSemidef`
     (certificate `x0² + 2r x0 x1 + x1² = (x0 + r x1)² + (1 - r²) x1²`).
   - `corr2_hadamard_self` : `(corr2 r) ⊙ (corr2 r) = corr2 (r^2)`
     (Schur squaring squares the off-diagonal parameter).
   - `corr2_det` : `(corr2 r).det = 1 - r^2`.
   - `corr2_hadamard_self_det` : `((corr2 r) ⊙ (corr2 r)).det = 1 - r^4`.
   - `corr2_det_le_hadamard_self_det` : `|r| ≤ 1 → (corr2 r).det ≤ ((corr2 r) ⊙ (corr2 r)).det`.
   - `corr2_det_lt_hadamard_self_det` : `0 < r^2 → r^2 < 1 → (corr2 r).det < ((corr2 r) ⊙ (corr2 r)).det`.

### Sanity anchor that is NOT new content

`ShannonC7.Schur2x2.hadamard_posSemidef_two` — the 2×2 PSD statement
`(A ⊙ B).PosSemidef` for 2×2 PSD real `A, B`. It is a one-line specialization
(`hA.hadamard hB`) of Mathlib v4.32.2's general Schur Product Theorem
`Matrix.PosSemidef.hadamard` (`staging/.lake/packages/mathlib/Mathlib/Analysis/Matrix/Order.lean:239`),
which `ShannonC7/` already uses directly (e.g.
`ShannonC7/AsymptoticSpectrumProbe.lean:561`, `ShannonC7/StructuralBounds.lean:2107-2108`,
`ShannonC7/SheafAndSFTBarriers.lean:86`). It is labelled in the `.lean` doc
comment and here as a specialization, not a new theorem.

### Relation to barrier infrastructure (Bucket 26)

Master Obstruction Map Bucket 26 states that, by the Schur Product Theorem,
if `G` has an orthonormal representation with Gram matrix `X`, then `X ∘ X`
is again positive semidefinite with the same diagonal and non-edge zero
pattern, so the Schur square `G^{∘2}` is a valid but strictly weaker
representation (its edge entries are squared: `0.555 ↦ 0.308`) and can never
beat `ϑ(C7)^d`. The general PSD statement is Mathlib's `PosSemidef.hadamard`.
What is new here is the exact 2×2 determinant identity/inequality and the
`corr2` model showing quantitatively that Schur squaring maps the
off-diagonal `r ↦ r²` and strictly increases the determinant `1 - r² ↦ 1 - r⁴`
for `0 < |r| < 1` (strictly moves a non-diagonal 2×2 feasible point into the
interior). No new `Θ(C7)` bound or candidate is claimed: `is_candidate=false`,
the tournament gate was not run, and no closed engine is reopened.

### Duplicate check

- Mandated `scripts/archive_search.py "<terms>" --lean` was attempted with
  `"Schur product"` and `"Hadamard determinant PSD"`; it fails on this macOS
  workspace (`FileNotFoundError: /System/Volumes/Data/home/callard/shannon/.agents/state`,
  hardcoded `/home/callard` paths). The lead confirmed this breakage; fallback
  was `grep` over `ShannonC7/` and the staged Mathlib sources.
- `grep -rnE 'Schur|schur|hadamard|Hadamard|entrywise' ShannonC7/` → 29 matches
  (listed in `inventory.json` → `prior_art_check`): only direct uses of
  Mathlib's `hadamard` PSD API and word mentions of entrywise nonnegativity;
  **no** determinant/Hadamard lemma in `ShannonC7/`.
- `grep -rnE 'det_hadamard|det_mul_le_det|corr2|Schur2x2|SchurProduct' ShannonC7/`
  → no matches: all new names are unique.
- Staged Mathlib v4.32.2 grep: `Matrix.PosSemidef.hadamard` and
  `Matrix.PosDef.hadamard` exist (so the bare 2×2 PSD corollary is duplicate);
  grep for `det.*[Hh]adamard|[Hh]adamard.*det|Oppenheim|schur.*det` gives only
  unrelated `HadamardMatrix.lean` results; no Hadamard-product determinant
  inequality was found.

## 2. Inventory (documentation only — not new proofs)

`inventory.json` covers the six assigned modules. Counts are top-level
declarations from `grep -cE '^(private |protected )?(noncomputable )?(theorem|lemma|def|structure|abbrev|inductive|instance) '`
and include `private` declarations.

| Module | Lines | def | theorem | lemma | structure | abbrev | inductive | total |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `ShannonC7/ConicSubmultCollapse.lean` | 1524 | 7 | 18 | 12 | 1 | 0 | 0 | 38 |
| `ShannonC7/HigherOrderPartitionRank.lean` | 783 | 5 | 13 | 10 | 1 | 0 | 0 | 29 |
| `ShannonC7/SheafAndSFTBarriers.lean` | 472 | 10 | 9 | 2 | 2 | 0 | 0 | 23 |
| `ShannonC7/SlicePotentialBarrier.lean` | 591 | 2 | 24 | 1 | 0 | 0 | 0 | 27 |
| `ShannonC7/UniversalSOSAndTensorBarriers.lean` | 2273 | 33 | 18 | 41 | 2 | 0 | 0 | 94 |
| `ShannonC7/MinrankLower.lean` | 2401 | 37 | 40 | 13 | 2 | 2 | 3 | 97 |
| **Total** | **8044** | **94** | **122** | **79** | **8** | **2** | **3** | **308** |

Roles (full details, signatures, reusable proof structures in `inventory.json`):

- **`ConicSubmultCollapse`** — universal `⊗`-closed copositive-cone collapse to
  PSD: copositivity of `Z_E2 ⊗ B` forces `B` PSD (symmetrized); family/slack
  reductions to `lovaszTheta G ≤ t`; explicit `A3 ∈ PSD₃+NN₃` with `A3⊗A3`
  not copositive; all-tensor-powers classification (symmetric and asymmetric).
- **`HigherOrderPartitionRank`** — any clique tensor of order `m ≥ 2` over any
  field `F` with partition (or slice) rank `≤ k` yields a fitting matrix over
  `AlgebraicClosure F` of rank `≤ k`; universal `C7 → 4`, `C7^⊠2 → 12`,
  `C7^⊠3 → 35` obstructions for all `m ≥ 2` and all fields.
- **`SheafAndSFTBarriers`** — rank-`r` block-PSD cellular sheaf certificates
  collapse to `lovaszTheta G ≤ t`; exact integer octonion model with
  non-associativity witness and exact `octX * conj(octX)^T = 2 I₃`; every
  2-state delayed-separation SFT spectral radius / min row sum / real
  eigenvalue modulus is `≤ indepWeight`.
- **`SlicePotentialBarrier`** — telescoping slice-potential bounds for
  `C_p ⊠ G` and `C7 ⊠ G`; alternating 2-cycle barrier `α(G) ≤ 2μ`; tight
  `halfCardPotential`; certified `21/2`, `35`, `231/2` period-7 barriers for
  `C7`, `C7^⊠2`, `C7^⊠3`. Strict leaf module.
- **`UniversalSOSAndTensorBarriers`** — universal submultiplicativity no-go
  (`F 2 > 21/2`, `F 2² ≥ 108`, `Θ(C7)^d ≤ F d`); exact Tier-1a SDP collapse
  `tier1aObj(4q) = ϑ(C7)^{4q}` via explicit Fourier-cosine certificate `M4`
  and exact `ℤ[cos(π/7)]` arithmetic; no low-degree clique tensor (char 0)
  and `CW_q` slice-rank ≤ 3 / no multilinear restriction to `C7`,
  `C7^⊠2`, `C7^⊠3`.
- **`MinrankLower`** — pure-kernel SAC refutation certificates:
  `minrk_F(C7^⊠2) ≥ 12 > ϑ(C7)²` and `minrk_F(C7^⊠3) ≥ 35` over every field;
  includes `sac_refutation_sound`, `exists_normalized_factorization_of_fitting`,
  the `Tree512`/`RowState`/`SacTrace` verifier, and the `k2`/`k3` traces.

Cross-module dependencies: `MinrankLower` feeds `HigherOrderPartitionRank`
(12/35); `UniversalSOSAndTensorBarriers` imports `HigherOrderPartitionRank`;
`SlicePotentialBarrier` is a leaf; all names are in namespace `ShannonC7`
and unique. The inventory is documentation; no claim in it is new, and every
entry cites an existing compiled theorem name.

## 3. What failed or was killed

- `scripts/archive_search.py` is unusable in this macOS workspace (hardcoded
  `/home/callard` path → `FileNotFoundError`); fell back to grep as above.
  This is a tooling blocker only; no mathematical claim depends on it.
- No mathematical claim was killed. Draft compile errors during iteration
  (swapped `rcases` branches in the strictness proof; a `positivity` step that
  needed `mul_self_pos`; a `simp` set that left matrix-literal entries
  unreduced) were fixed before the final log; final log has no errors/warnings.
- No `sorry`, `admit`, custom axiom, `native_decide`, or `partial` remains.

## 4. Environment notes

- Compile used the lead-prepared `pod5_lean/staging` copy with the Mathlib
  v4.32.2 olean cache; only `lake env lean` was invoked (no `lake build`,
  no `lake exe cache get`). `ShannonC7.Defs` was not needed (Mathlib-only file).
- `inventory.json` and `submission.json` parse as valid JSON.
