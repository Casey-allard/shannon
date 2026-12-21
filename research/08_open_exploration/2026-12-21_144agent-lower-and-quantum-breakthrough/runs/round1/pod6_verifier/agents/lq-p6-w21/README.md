# w21 — Synthetic toy POVM / Gram verifier fixtures

**Status:** complete, deterministic self-test (12 fixtures: 4 positive controls,
8 targeted bad variants; all expected verdicts and exact failing-check sets
matched; exit code 0).

> **SYNTHETIC TOY TEST DATA ONLY.**
> Every fixture here is a small constructed matrix object for exercising
> verifier logic: Hermiticity, positivity, completeness, `rho`-weighted
> orthogonality, and Gram PSD/residual checks. **None of these is a code on
> `C7⊠²`, none is an `m=11` POVM witness, and none is evidence for or against
> `alpha*(C7⊠²)=10/11` or any `Θ(C7)` bound.** The toy graph
> (`toy_claw_K1_6`, 7 vertices, `m ∈ {2,3}`, `r ∈ {1,2}`) is deliberately
> unrelated to `C7⊠²`. Each `fixtures/<id>/metadata.json`, the manifest, and
> the checker report carry this notice and the label
> `SYNTHETIC_TOY_FIXTURE_NOT_ALPHA_STAR_CLAIM`.

## 1. What is being tested

These fixtures exercise the Gram/orthogonality half of the campaign verifier
on a **toy graph** and a **trivial rank-one classical coding fixture**.

Toy graph `toy_claw_K1_6`: vertex set `{0,1,...,6}`, centre `0`, leaves
`1..6`, edges `{0,k}` for `k=1..6`. Two vertices are **confusable** iff they
are equal or joined by an edge. Recomputing here: 19 ordered confusable
vertex pairs (centre row 7; each leaf row 2), and `C(3,2)*19 = 57` ordered
cross-message pair-blocks for `m=3`.

A fixture stores four `.npy` arrays inside `matrices.npz`:

| array | shape | role |
| :--- | :--- | :--- |
| `rho` | `(r, r)` | shared-state reduced operator on the `r`-dimensional support (Hermitian PSD) |
| `effects` | `(m, n, r, r)` | POVM elements `A_i^u`, message `i`, toy-graph vertex `u` |
| `gram` | `(m*n, m*n)` | Gram matrix `G[(i,u),(j,v)] = <v_i^u, v_j^v>` of the rank-one frame realization `V V^*` |
| `frames` | `(m, n, r)` | vectors `v_i^u ∈ C^r` realizing `beta_i^u = v_i^u (v_i^u)^*` and `A_i^u = rho^{-1/2} beta_i^u rho^{-1/2}` |

Contract checked (the α* operator condition specialized to the toy data):

1. `rho` Hermitian PSD; each `A_i^u` Hermitian PSD; `G` Hermitian PSD.
2. **Completeness:** `Σ_u A_i^u = I_r` for every message `i`.
3. **Zero-error / orthogonality:** `A_i^u rho A_j^v = 0` for all `i ≠ j` and
   all confusable `(u,v)` (both `u=v` and adjacent distinct vertices).
4. **Gram residual:** masked cross-message Gram entries
   `G[(i,u),(j,v)] = 0` for all `i ≠ j` and confusable `(u,v)`.
5. Auxiliary frame-side checks (rank-one fixtures): `Σ_u v_i^u (v_i^u)^* = rho`
   and `G = V V^*`.
6. **Metadata integrity:** per-array `sha256` of raw C-contiguous bytes,
   `shape`, `dtype`, `nbytes`; `matrices.npz` file `sha256`; manifest stores
   `metadata.json` and `matrices.npz` hashes.

All fixtures here are deterministic `float64` / `complex128`; **no exact
rational or algebraic quantum claim is made**. The verification is by the
independent checker script, not by proof.

## 2. Tolerances (checker-owned; mirrored in manifest for cross-check)

| check | pass condition |
| :--- | :--- |
| `effect_orthogonality` | `max_{i<j, confusable (u,v)} ‖A_i^u rho A_j^v‖_F ≤ 1e-12` |
| `gram_residual` | `max_{i<j, confusable (u,v)} |G[(i,u),(j,v)]| ≤ 1e-12` |
| `completeness` | `max_i ‖Σ_u A_i^u − I_r‖_F ≤ 1e-12` |
| `frames_completeness` | `max_i ‖Σ_u v_i^u (v_i^u)^* − rho‖_F ≤ 1e-12` |
| `rho_hermitian`, `effects_hermitian`, `gram_hermitian` | Hermitian residual `‖X − X^*‖_F ≤ 1e-12` |
| `gram_consistency` | `‖G − V V^*‖_F ≤ 1e-12` |
| `rho_psd`, `effects_psd`, `gram_psd` | minimum eigenvalue `≥ −1e-10` |
| `dimensions` | `rho:(r,r)`, `effects:(m,n,r,r)`, `gram:(m*n,m*n)`, `frames:(m,n,r)` (if present), valid toy graph |
| `metadata_integrity` | all hashes/shapes/dtypes match, npz and metadata match manifest |

The `1e-12` orthogonality threshold is exercised on both sides by
`boundary_good_below_tol` (residual `5.773503e-13`, passes) and
`bad_gram_residual_above_tol` (same construction with `delta` 100× larger,
residual `5.773503e-11`, fails).

## 3. Fixture catalog and observed results

Report artifacts: `results/check_report.json` and `results/check_report.txt`.
All residuals below are the actual values from the latest self-test run.

| fixture | dtype | m,n,r | verdict | failing checks | key observed residual |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `good_real_diag_m3_r2` | float64 | 3,7,2 | **PASS** | — | completeness `2.22e-16`; orth `0`; gram residual `0` |
| `good_complex_rotated_m3_r2` | complex128 | 3,7,2 | **PASS** | — | completeness `4.71e-16`; orth `0`; gram residual `0` |
| `good_trivial_r1_m2` | float64 | 2,7,1 | **PASS** | — | all primary residuals `0` |
| `boundary_good_below_tol` | float64 | 3,7,2 | **PASS** | — | orth = gram residual = `5.773503e-13` (`< 1e-12`) |
| `bad_nonpsd_effect` | float64 | 3,7,2 | FAIL | `effects_psd` | min eig `-0.2` at `[0,1]` (2 effects below floor) |
| `bad_nonpsd_gram` | complex128 | 3,7,2 | FAIL | `gram_consistency`, `gram_psd` | Gram min eig `-0.5`; consistency residual `0.5` |
| `bad_confusable_overlap_same_vertex` | float64 | 3,7,2 | FAIL | `effect_orthogonality`, `gram_residual` | `1/3` at message pair `(0,1)`, vertex pair `(1,1)` |
| `bad_confusable_overlap_adjacent` | float64 | 3,7,2 | FAIL | `effect_orthogonality`, `gram_residual` | `1/3` at `(i,j,u,v)=(0,2,1,0)` (leaf 1 vs centre 0) |
| `bad_unequal_completeness` | float64 | 3,7,2 | FAIL | `completeness`, `frames_completeness` | effect completeness `1.0` (message 2); frame `2/3` |
| `bad_wrong_dimension` | complex128 | 3,7,2 | FAIL | `dimensions` | `rho shape [3,3] != (2,2)`; numeric checks skipped |
| `bad_gram_residual_above_tol` | float64 | 3,7,2 | FAIL | `effect_orthogonality`, `gram_residual` | `5.773503e-11` at `(0,1,1,1)` |
| `bad_hash_metadata_mismatch` | float64 | 3,7,2 | FAIL | `metadata_integrity` | recorded `effects` sha256 differs from actual array digest |

Summary from `results/check_report.json`:
`total=12`, `computed_pass=4`, `computed_fail=8`,
`fixtures_expected_match=12`, `tolerance_contract_matches=true`,
`all_expected_match=true`, **`selftest_pass=true`**.

### Positive fixtures

- **`good_real_diag_m3_r2`** — real diagonal `rho = diag(1/3, 2/3)`; each
  message `i∈{0,1,2}` uses disjoint leaves `1+2i` (label `e0`, weight `1/3`)
  and `2+2i` (label `e1`, weight `2/3`). Effects are diagonal rank-one
  projectors (order-2 zero-error states), centre effects zero. Trivial
  classical code on the toy claw.
- **`good_complex_rotated_m3_r2`** — same assignments in a complex rotated
  basis `U` with `θ=0.37`, `φ=0.41`; `rho = U diag(1/3,2/3) U^*` is
  non-diagonal Hermitian, effects are `U diag(e_a) U^*` projectors. Exercises
  complex128 Hermitian/eigenvalue/Gram code paths.
- **`good_trivial_r1_m2`** — genuinely rank-one classical code with local
  dimension `r=1`: two messages at nonadjacent leaves 1 and 2, scalar effects
  `1`; `rho=[[1]]`.
- **`boundary_good_below_tol`** — shared-leaf construction with controlled
  perturbation `δ=1e-12`, giving masked overlap `sqrt(1/3)·δ =
  5.773503e-13 < 1e-12`. Expected **PASS** under the declared tolerance;
  demonstrates the verifier does not require exact zero.

### Bad fixtures and what each isolates

- **`bad_nonpsd_effect`** — message 0 effects at leaves 1,2 replaced by
  `diag(1.2,-0.2)` and `diag(-0.2,1.2)` (Hermitian, still sum to `I_2`,
  min eigenvalue `-0.2`). Only `effects_psd` fails; completeness and
  orthogonality still hold. Frames/gram remain the good base's reference
  decomposition (documented in metadata) so positivity is isolated.
- **`bad_nonpsd_gram`** — good complex base with stored `gram[0,0] -= 0.5`
  (from `1/3` to `-1/6`), giving Gram min eigenvalue `-0.5`. Fails
  `gram_psd`; the auxiliary `gram_consistency` check also fails by `0.5`.
- **`bad_confusable_overlap_same_vertex`** — messages 0 and 1 both put
  label `e0` on the same leaf 1 (self-confusable), yielding overlap
  `λ0 = 1/3` at `(i,j,u,v)=(0,1,1,1)`. Same-vertex masked residual `1/3`,
  adjacent masked residual `0`. Only orthogonality/Gram residual fail.
- **`bad_confusable_overlap_adjacent`** — message 2 puts label `e0` at the
  centre vertex 0 (adjacent to every leaf), overlapping message 0 at leaf 1
  and message 1 at leaf 3 with residual `λ0 = 1/3`. Adjacent masked residual
  `1/3`, same-vertex `0`; tests adjacency confusability distinct from
  same-vertex overlap.
- **`bad_unequal_completeness`** — message 2's leaf-6 frame/effect is zeroed,
  so `Σ_u A_2^u = diag(1,0) ≠ I_2` (Frobenius residual `1`) and
  `Σ_u v_2^u (v_2^u)^* = diag(1/3,0) ≠ rho` (residual `2/3`). Only the two
  completeness checks fail.
- **`bad_wrong_dimension`** — `rho` stored as a 3×3 positive definite matrix
  while `effects/frames/gram` are built for `r=2`. Hashes and metadata are
  internally consistent (integrity passes); `dimensions` fails cleanly with
  `rho shape [3,3] != (2,2)`, and no exception is raised.
- **`bad_gram_residual_above_tol`** — controlled shared-leaf perturbation
  `δ=1e-10`; masked effect/Gram residual `sqrt(1/3)·δ = 5.773503e-11`, above
  `1e-12`. Completeness `2.22e-16`, frames completeness `1.83e-26`, PSD and
  consistency all pass, isolating the threshold failure.
- **`bad_hash_metadata_mismatch`** — good real base, but metadata records a
  deliberately wrong `sha256` for `effects` (npz file hash and manifest hashes
  are otherwise consistent). Only `metadata_integrity` fails.

## 4. Shape / dtype / hash metadata

Each fixture directory contains:

- `matrices.npz` — arrays as listed above, saved with `np.savez`
  (loaded with `allow_pickle=False`).
- `metadata.json` — `schema`, `fixture_id`, `label`, `synthetic`, `notice`,
  description/construction, `toy_graph`, declared `m/n/r`,
  `npz_sha256`, `npz_nbytes`, `hash_rule`, `arrays` (name → `{shape, dtype,
  nbytes, sha256}`), `expected` (`verdict`, `failing_checks`).

`fixtures/manifest.json` indexes all 12 fixtures and records each fixture's
`expected_verdict`, `expected_failing_checks`, `npz_sha256`, and
`metadata_sha256` (sha256 of the `metadata.json` file bytes). Hash rule:

- per-array sha256 = sha256 of `np.ascontiguousarray(arr).tobytes()` (raw
  array bytes as stored; dtype and shape checked separately);
- `npz_sha256` = sha256 of the `matrices.npz` file bytes;
- manifest `metadata_sha256` = sha256 of the `metadata.json` bytes.

Cross-check: all 12 `matrices.npz` digests were independently confirmed with
`/usr/bin/shasum -a 256` against `metadata.json` (`0` mismatches).

## 5. Reproduce / run

From this directory
(`runs/round1/pod6_verifier/agents/lq-p6-w21/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_fixtures.py

CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  check_povm_fixtures.py --selftest
echo "exit=$?"
```

Observed: build `exit=0`; checker `exit=0`; stdout summary:

```
summary: total=12 computed_pass=4 computed_fail=8 fixtures_expected_match=12
tolerance_contract_matches=True all_expected_match=True SELFTEST_PASS=True
```

The checker writes `results/check_report.json` and `results/check_report.txt`.
`--selftest` asserts both the computed verdicts and the **exact** set of failed
checks against `fixtures/manifest.json` and each fixture's `metadata.json`
`expected` block; it also checks the manifest's declared tolerance contract
equals the checker's own constants. Exit code is nonzero on any mismatch.
`check_fixture_dir(fixture_dir, manifest_entry)` and `run_all(root, manifest)`
are importable for reuse by the lead's integration.

## 6. Files

- `build_fixtures.py` — deterministic generator of all 12 fixture directories
  and `fixtures/manifest.json` (no external inputs; numpy only).
- `check_povm_fixtures.py` — **independent** checker (does not import the
  builder; recomputes confusability from the toy edge list and owns its own
  tolerance constants); CLI + importable functions.
- `fixtures/manifest.json` — index, notices, tolerance contract, expected
  verdicts, hashes.
- `fixtures/<fixture_id>/{matrices.npz,metadata.json}` — 12 fixtures
  (4 positive, 8 negative), 24 data/metadata files.
- `results/check_report.json`, `results/check_report.txt` — captured checker
  evidence (last run: `SELFTEST_PASS=True`).
- `README.md`, `submission.json` — this report and evidence-contract entry.

## 7. Scope limits / non-claims

- These are **synthetic toy fixtures**, not a real `m=11` code on `C7⊠²`
  (which remains open) and not an `alpha*=11` claim. No `Theta(C7)` bound,
  corridor movement, or spectral/upper-bound proposal is made; no closed
  bucket (1–37) is revived or addressed.
- Floating-point `float64`/`complex128` fixtures only; the `1e-12`/`1e-10`
  thresholds are engineering tolerances, not proofs. A real quantum claim
  still needs the lead's verifier and independent red-team / exact receipts.
- Only `m ≤ 3`, `r ≤ 2`, toy claw `K_{1,6}`, and trivial rank-one classical
  codes are covered; no NPA/SDP residual logic, no rational torus or discrete
  `Z7^d` witness logic, no Lean axiom logic, no real `C7⊠²` `m=11` Gram.
- Files here were written only under
  `runs/round1/pod6_verifier/agents/lq-p6-w21/`; no git commands, no edits to
  `checks/verify_lower_and_quantum.py` or other pods' files, no packages
  installed, no `__pycache__`/binaries left.
