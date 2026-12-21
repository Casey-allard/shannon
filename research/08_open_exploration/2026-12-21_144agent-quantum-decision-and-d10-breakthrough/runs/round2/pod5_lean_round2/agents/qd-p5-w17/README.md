# qd-p5-w17 (Round 2) — rational_farkas block PSD readiness

**Round 2, Pod 5, task-45 Priority A.** Status: compiled, soundness-proved,
pinned-verifier replay **392/392 checks passed** (accepted, verified).

## Deliverables
`qd-p5-w17.lean` (93 declarations), `compile.log` (93 `#print axioms` lines),
`axioms.log`, `exit_code.txt` (`0`), `time.log` (real 5.08 s),
`lean_manifest.json` (strict `lean_module/v1.1.0`), `make_manifest.py`,
`verifier_result.json`, `verifier_stdout.txt`, `audit_psd_fixtures.py`,
`audit_psd_fixtures.json`, `README.md`, `submission.json`.

## What is new in Round 2
The full Round-1 development is retained unchanged: executable exact rational
symmetric PSD checker `p5PsdCheck` (fixed-order diagonal LDL^T / Schur
complement, zero-row drop, symmetry check; structural recursion on `n`), its
soundness `p5PsdCheck_sound : p5PsdCheck n A = true -> p5Symm A ∧ p5PSD A`,
the inductive Schur/zero-row PSD steps, the exact Schur identity, concrete
examples and PD-subclass completeness.

New bridge to `checks/verify_rational_farkas.py --schema` v1.1.0:
* `p5BlockPSD S := p5Symm S ∧ p5PSD S` — exactly the rational_farkas dual
  block obligation `S_b = Σ_k y_k C_{b,k} ⪰ 0` (per block, same exact rational
  symmetric Gaussian elimination).
* `p5BlockPSD_of_check : p5PsdCheck n S = true -> p5BlockPSD S`.
* `p5Frob C X := Σ_{i,j} C_ij X_ij` and
  `p5Frob_rankOne : p5Frob (x x^T) S = p5QForm S x`.
* `p5DenseBlock` embeds JSON dense `n×n` rational blocks;
  `p5SparseBlock` embeds rational_farkas `{"sparse":[[i,j,rat],...]}`
  upper-triangle blocks with symmetric completion.
* Optional `psd_factors` forms (`weights+vectors`, `L,D`) are handled by the
  external verifier; a dual block `S_b` factorized as `L D L^T` with `D≥0`
  or `Σ w_j v_j v_j^T` with `w_j≥0` can be checked directly by the same
  `p5PsdCheck` on `S_b` or via the rank-one pairing lemma above.

## Kernel-decided exact rational block fixtures (`decide +kernel`)
| Fixture | Source | Result |
|---|---|---|
| `p5FixtureDense6` 6×6 dense PSD | Pod4 `qd-p4-w14` `proto_VQ_A2std_d6` (exact rational A) | `p5FixtureDense6_check : p5PsdCheck 6 (p5DenseBlock 6 …) = true` |
| `p5FixtureDense12` 12×12 dense PSD | Pod4 `qd-p4-w14` `proto_VQ_A2_std_d12` | `p5FixtureDense12_check = true` |
| `p5FixtureDenseRat3` 3×3 dense rational | non-integer coefficients `1/2,1/3,1/6,1/4` | `p5FixtureDenseRat3_check = true` |
| `p5FixtureSparse8` 8×8 sparse rational PSD | upper-triangle list, diag `1/2`, offdiag `-1/4` | `p5FixtureSparse8_check = true` |
| `p5FixtureDenseIndef3` | `[[1,2,0],[2,1,0],[0,0,1]]` | `p5FixtureDenseIndef3_reject = false` |
| `p5FixtureDense6Asym` tampered | `(0,1)` changed `-7 → 7` only | `p5FixtureDense6Asym_reject = false` |
| `p5FixtureSparseIndef2` sparse tampered | `[[0,1],[1,0]]` from `(0,1)=1` | `p5FixtureSparseIndef2_reject = false` |

Each accepted fixture also yields `p5BlockPSD` (`p5Fixture*_blockPSD`) via
`p5BlockPSD_of_check`.

## V_Q / Pod1 rational dual block mapping and expected kernel cost
For the V_Q-strengthened system (Pod1 `VQ_MODEL_INTERFACE.md`, corrected sign):
32 rational PSD blocks with dimensions
`[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`
(22 prior + 10 V_Q; max `n=96`); plus up to 44 1×1 inequality slack blocks if
inequalities are encoded as PSD blocks (≤76 blocks). For a Farkas multiplier
vector `y`, each rational_farkas block obligation is the single symmetric
matrix `S_b = Σ_k y_k C_{b,k}`; instantiate `p5PsdCheck n_b S_b = true` (or
kernel-reduce it) and apply `p5BlockPSD_of_check` to obtain the exact
rational_farkas block condition. Kernel cost is exact rational elimination
`O(n_b^3)` multiply-subtract/gcd operations per block: worst block `n=96`
≈ 295k rational ops (`n(n-1)(2n-1)/6` Schur updates), sum over blocks
≈ 2.3M rational ops dense; sparse/low-rank blocks or an explicit
`L D L^T` / `weights+vectors` factorization reduce this. All arithmetic is
`Rat` in the kernel (no floats). The current `verify_rational_farkas.py`
v1.1.0 keeps `{"sparse": ...}` coefficient matrices and sparse free-variable
rows sparse (it accumulates `S_b` per block without densifying the full
`L × Σ n_b²` table; use sparse encodings for any full VQ manifest). Densifying
all coefficients by hand would be impractical; a pre-aggregated per-block
`S_b` (or per-block factorization) is an alternative handoff.

## Verifier PSD-decision audit
`audit_psd_fixtures.py` calls the pinned verifier's own
`symmetric_psd_evidence` on all 7 fixtures above: **7/7 agree** with the
kernel Lean results and exact PSD status (`audit_psd_fixtures.json`,
`all_match: true`). The verifier `--selftest` is **50/50** with exhaustive
exact 3×3 cross-check **729/729** mismatches 0.

## Honest status / blockers
* No exact rational V_Q system or dual certificate existed at delivery
  (Pod1 `VQ_exact_rational_*` PENDING; Pod4 w14 confirms). This is readiness
  plus fixture certification, not a VQ exclusion certificate.
* v1.1.0 supports sparse coefficient matrices, but the exact rational VQ
  system + rational dual do not yet exist; no full VQ manifest was verified
  here.
* Axioms: all 93 declarations subset `{propext, Classical.choice, Quot.sound}`;
  imports `Init`, `Init.Omega`; zero forbidden static tokens; zero `#eval`,
  `native_decide`, `sorry`, `admit`, custom `axiom`.
