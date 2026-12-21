# p5-w17 — Hadamard/Schur product of 2×2 real symmetric PSD matrices

**Worker:** `p5-w17` (Pod 5, Lean 4 formalizer & lemma library)  
**Status:** `proved (Lean)` — kernel-checked, `exit_code=0`, no forbidden tokens or axioms.  
**Candidate?** No (`is_candidate=false`, `gate_passed=false`); this is reusable barrier infrastructure, not a Θ(C₇) candidate.

## Files

- `SchurProduct2x2.lean` — standalone module importing only `Mathlib`.
- `SchurProduct2x2.lean.compile.log` — exact `lake env lean` command, output, `#print axioms`, and `exit_code=0`.
- `submission.json` — machine-readable record.

## What is proved in Lean

The symmetric 2×2 matrix encoded by `(a, b, c)` is `[[a, b], [b, c]]`.

```lean
def PSD2 (a b c : ℝ) : Prop := 0 ≤ a ∧ 0 ≤ c ∧ b ^ 2 ≤ a * c
def QForm2 (a b c : ℝ) : Prop := ∀ x y : ℝ, 0 ≤ a * x ^ 2 + 2 * b * x * y + c * y ^ 2
```

All declarations are in namespace `SchurProduct2x2`:

| Theorem | Statement |
|---|---|
| `psd2_zero` | `PSD2 0 0 0` |
| `psd2_one` | `PSD2 1 0 1` |
| `psd2_smul` | `0 ≤ t → PSD2 a b c → PSD2 (t*a) (t*b) (t*c)` |
| `psd2_iff_quadratic_nonnegative` | `PSD2 a b c ↔ QForm2 a b c` |
| `psd2_add` | `PSD2 a b c → PSD2 a' b' c' → PSD2 (a+a') (b+b') (c+c')` |
| **`hadamard_psd2`** | `PSD2 a b c → PSD2 a' b' c' → PSD2 (a*a') (b*b') (c*c')` |
| `psd2_entrywisePow` | `PSD2 a b c → ∀ n : ℕ, PSD2 (a^n) (b^n) (c^n)` |
| `psd2_hadamardSquare` | `PSD2 a b c → PSD2 (a^2) (b^2) (c^2)` |
| `gram2_psd2` | For any real inner-product space and `u v : E`: `PSD2 (‖u‖^2) ⟪u,v⟫_ℝ (‖v‖^2)` |
| `gram2_hadamard_psd2` | Hadamard product of two 2×2 Gram matrices: `PSD2 (‖u‖²*‖u'‖²) (⟪u,v⟫*⟪u',v'⟫) (‖v‖²*‖v'‖²)` |
| `gram2_entrywisePow_psd2` | Every entrywise power of a 2×2 Gram matrix is `PSD2` |
| `gram2_hadamardSquare_psd2` | The entrywise square of a 2×2 Gram matrix is `PSD2` |

### Proof outline

- **Hadamard closure.** Multiply `b^2 ≤ a*c` and `b'^2 ≤ a'*c'` using nonnegativity
  of the diagonal entries, then rearrange to `(b*b')^2 ≤ (a*a')*(c*c')`.
- **Quadratic-form equivalence.** For `a > 0`, the identity
  `a * (a*x^2 + 2*b*x*y + c*y^2) = (a*x + b*y)^2 + (a*c - b^2)*y^2`
  gives one direction; the boundary case `a = 0` forces `b = 0`. Conversely, test
  `(c, -b)` when `c > 0`; test `(-b, a)` when `c = 0 < a`; and test `(±1, 1)`
  when `c = 0 = a` to force `b = 0`.
- **Gram corollary.** Cauchy–Schwarz `|⟪u,v⟫_ℝ| ≤ ‖u‖*‖v‖` is squared.
- **Powers.** Induction on `n` using `hadamard_psd2`; `n = 2` is the entrywise
  square `G^{∘ 2}`.

The compile log shows every listed theorem depends only on the permitted kernel
axioms `[propext, Classical.choice, Quot.sound]`.

## Relation to `G^{∘ 2}` and Bucket 26

`psd2_hadamardSquare` and `gram2_hadamardSquare_psd2` formalize the elementary
2×2 case of the fact that the entrywise square of a Gram/PSD matrix remains PSD.
That is the matrix-level operation behind `G^{∘ 2}` in the master obstruction
map, **Bucket 26**: by the Schur product theorem, `G^{∘ 2}` is itself an
orthonormal representation of `C_n^{⊠ d}`, so the frame-superoperator bound can
never beat `ϑ(C_7)^d` (and is strictly weaker when edge entries satisfy
`0 < G_edge < 1`, since `G_edge^2 < G_edge`). This file supports that existing
PSD obstruction; it does **not** remove it, revive it as a candidate, or give a
new Θ(C₇) bound. The closest closed bucket is **Bucket 3** (Hilbert-space / PSD
/ orthogonal representations); no closed assumption is broken, because no
upper-bound candidate is claimed.

## Prior art and honest novelty statement

The mathematical statement is the classical Schur (1911) product theorem, not a
new theorem:

- Mathlib v4.32.2 already proves the general theorem as
  `Matrix.PosSemidef.hadamard` in `Mathlib/Analysis/Matrix/Order.lean`
  (documented as “Schur product theorem”).
- `ShannonC7/AsymptoticSpectrumProbe.lean` already invokes it at line 561
  (`hX_ext_psd.hadamard hG_ext_psd`) inside `projRank_ge_lovaszTheta`; its
  header comment at lines 449–450 calls this the Bessel/Schur-product theorem.
- `ShannonC7/Lovasz.lean` already proves the general Gram-matrix PSD fact
  `posSemidef_gram_inner` (lines 41–46).
- Grep over `ShannonC7/` for `PosSemidef`, `Hadamard`, `Schur`, and `gram`
  found no existing standalone `PSD2` predicate or self-contained 2×2
  minor-inequality development. The new contribution of this worker is that
  standalone elementary formalization (explicit predicate, minor-inequality
  proof, quadratic-form equivalence, powers, and Gram instantiations), not new
  mathematics or a corridor movement.

**Archive-search note.** `scripts/archive_search.py` is broken in this macOS
workspace because it hardcodes `/home/callard/shannon` (consistent with the Pod
5 lead's message). Prior-art lookup was done with grep over `ShannonC7/` and a
temporary worker-local read-only adaptation of the search script
(`REPO_ROOT` repointed, archive sync/rebuild disabled, SQLite opened
`mode=ro&immutable=1`). All relevant hits were the Mathlib/ShannonC7 items
listed above. The temporary search tool and raw log were removed, leaving only
the deliverables.

## What is only documentation; what failed or was killed

- Only documentation: the relation to Bucket 26 / `G^{∘ 2}`, the prior-art
  mapping, and the statement that this cannot improve `ϑ(C_7)`.
- Nothing was killed or refuted. No numerical or gate claim is made. The module
  is not a Species 1/2 candidate and was not run through the 60-second gate.
- Final compilation is clean. Earlier draft compile attempts had two local
  proof-script issues, both fixed before the captured final log.

## Reproduce

From the lead-prepared `pod5_lean/staging` directory (do **not** run `lake build`
or `lake exe cache get`; the Mathlib olean cache was already prepared):

```bash
P="$PWD/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod5_lean"
cd "$P/staging"
lake env lean "$P/workers/p5-w17/SchurProduct2x2.lean"
```

The captured log uses the absolute path inside this workspace and records
`exit_code=0`.
