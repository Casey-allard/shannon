# w04 — Exact Gram/orthogonality verification for POVM codes on `C7 ⊠ C7`

Agent: `lq-pod6/lq-p6-w04` (Pod 6, Round 1, 2026-12-21 campaign).
Status: **computer-assisted (exact arithmetic) prototype + deterministic tests**;
no `m=11` witness is claimed. Scope: everything here is under
`runs/round1/pod6_verifier/agents/lq-p6-w04/`.

## Deliverables

| File | Purpose |
|---|---|
| `verify_povm_code.py` | Independent verifier prototype: manifest schema `w04-povm-witness-v1`, three representations (`frame_rank1`, `psd_operators`, `povm_effects`), exact-rational and float paths, `.npy/.npz` integrity (file + array sha256, shape, dtype). CLI + importable `verify_manifest()`. |
| `make_fixtures.py` | Deterministic generator for the 29-fixture synthetic suite under `fixtures/` (`fixtures/index.json` has expectations). |
| `selftest.py` | Runs all fixtures, unit tests of exact PSD/rank helpers, tolerance cap, exact nonzero residual checks, and fresh-subprocess CLI exit-code checks. Writes `results/selftest_report.json`. |
| `probe_shared_povm.py` | Black-box probe of the published shared verifier's `povm_code` acceptance conditions (shared verifier only invoked, never edited). Writes `results/shared_povm_probe.json` and `shared_probe/`. |
| `CLMW_C7SQ_DERIVATION.md` | Derivation of the exact CLMW condition for `C7 ⊠ C7`: β-operator, shared-state/POVM, rank-one frame forms; rank-deficient support subtlety; `m=11` condition counts; what a PASS certifies. |
| `povm_manifest.schema.json` | JSON Schema (draft 2020-12) documenting the manifest structure and required array roles. |
| `fixtures/`, `shared_probe/` | Generated data: 29 fixtures (13 expected PASS, 16 expected FAIL), 7 shared-verifier probes. |
| `results/` | Captured evidence (`selftest_report.json`, `selftest_stdout.txt`, `shared_povm_probe.json`, probe stdout/stderr, shared selftest output, shared schema snapshot). |
| `submission.json` | Evidence-contract record (agent, pod, claim, status, scripts, outputs, files, falsifier, closed-bucket check). |

## Exact CLMW condition for `C7 ⊠ C7` (summary; full derivation in `CLMW_C7SQ_DERIVATION.md`)

Vertices are `u=(a,b) ∈ Z7²` indexed `u=7a+b`. With
`δ7(x,y)=min((x-y) mod 7,(y-x) mod 7)`,

```
u=(a,b) confusable v=(c,d)  ⇔  δ7(a,c) ≤ 1 and δ7(b,d) ≤ 1.
```

This mask has 49 vertices, closed neighbourhood size 9, **441** ordered
confusable pairs and **196** undirected edges. The exact CLMW condition is:

```
∃ d ≥ 1,  ρ ⪰ 0 with Tr ρ = 1,  β_i^u ⪰ 0  (i=1..m, u ∈ Z7²) :
   ∑_u β_i^u = ρ            for every i,
   β_i^u β_j^v = 0          for all i ≠ j and all confusable (u,v).
```

Because the β's are PSD, `β_i^u β_j^v = 0 ⇔ Tr(β_i^u β_j^v) = 0` (the Gram
residual). Equivalent forms implemented by the verifier:

* **`frame_rank1`**: WLOG rank-one `β_i^u = w_i^u (w_i^u)^*`; the frame form is
  `W_i^* W_i = ρ` for all messages and `M ⊙ (W_i W_j^*) = 0` for `i ≠ j`.
  Gram residual: `max_{i<j, confusable (u,v)} |(w_i^u)^* w_j^v|`.
* **`psd_operators`**: explicit `β_i^u` matrices; residual
  `max |Tr(β_i^u β_j^v)|` and `β_i^u β_j^v = 0`.
* **`povm_effects`**: state `ρ` and POVMs `{A_i^u}` on `C^D`
  (`∑_u A_i^u = I_D`), zero-error condition on the support of `ρ`:
  `P A_i^u P ρ P A_j^v P = 0` with `P` the support projector, equivalently
  `β_i^u β_j^v = 0` for `β_i^u = ρ^{1/2}(A_i^u)^T ρ^{1/2}`. Residual:
  `max |Tr(β_i^u β_j^v)| = max |Tr(ρ C_i^u ρ C_j^v)|`, `C_i^u = P A_i^u P`.
  The support compression is required: the ambient statement
  `A_i^u ρ A_j^v = 0` is strictly stronger when `rank ρ < D` (counterexample in
  the derivation §3.1).

For `m = 11`: `C(11,2) · 441 = 55 · 441 = 24,255` independent constrained
operator/Gram zeros; `11 · 49 = 539` vectors/operators per message family.

## Manifest schema (`w04-povm-witness-v1`)

Top-level fields: `manifest_version`, `witness_id`, `graph`
(`name ∈ {C7, C7_box_C7}`, `num_vertices`, optional `confusable_mask_sha256`),
`representation`, `m`, `rank`, `local_dimension`, `layout` (`dense|sparse`),
`arithmetic` (`float64|complex128|exact_rational`), optional `effects_rank`
(`one|general`), optional `tolerances`, `files`, `arrays`, free `provenance`.

* `files`: manifest-relative path → `{format: npz|npy, sha256 (raw bytes), nbytes}`.
* `arrays`: role → `{file, key, shape, dtype, sha256}` where `sha256` is over
  the C-contiguous raw bytes of the loaded array. `.npy` uses `key: null`.
* Arrays by representation (numeric float roles; exact-rational roles are
  `*_num`/`*_den` int64 pairs with positive denominators):
  * `frame_rank1` dense: `vectors` `(m,49,r)`; sparse: `messages`, `vertices`,
    `vectors` `(k,r)` (rows are `w_i^u`; missing sites are zero).
  * `psd_operators` dense: `operators` `(m,49,D,D)`; sparse: `messages`,
    `vertices`, `operators` `(k,D,D)`.
  * `povm_effects` dense: `rho` `(D,D)`, `effects` `(m,49,D,D)`; sparse:
    `messages`, `vertices`, `rho`, `effects` `(k,D,D)`.
* `frame_rank1` requires `local_dimension == rank` (vectors live in `C^r`).
  `psd_operators` / `povm_effects` require `local_dimension` equal to the
  matrix dimension `D` (`D ≥ rank`).
* Sparse index arrays are int64; out-of-range, duplicate or non-integer sites
  are rejected. Graph mask is constructed from the definition by the verifier;
  optional `confusable_mask_sha256` is compared against the canonical hash.

## Checks implemented by `verify_povm_code.py`

Integrity: `manifest_structure`, `graph_spec`, `tolerances`, `arrays_files`,
`arrays_load`, `arrays_shape`, `arrays_dtype`, `arrays_sha256`.
Content: `structure`, `hermitian`, `psd`, `completeness` (equal frame/operator
sums `= ρ`, or `∑_u A_i^u = I_D`), `trace_normalization` (`|Tr ρ − 1|`),
`rank_declared`, `rank_one_consistency`, `rank_attainment`,
`gram_orthogonality`.

* Float tolerances (hard cap 1e-12; manifest can only make them stricter):
  Gram residual strictly `< 1e-12`; PSD `min_eig ≥ −1e-12`; Hermiticity,
  completeness, trace `≤ 1e-12`. Rank uses a fixed relative cutoff `1e-9`.
* Exact-rational mode: all linear algebra over `fractions.Fraction`
  (Hermiticity/symmetry, PSD by symmetric congruence elimination, rank by
  Gaussian elimination, rational support projector `B(B^T B)^{-1}B^T`).
  Every required zero must be exactly zero; no float tolerance enters.

## Fixture suite and evidence

29 fixtures, generated by `make_fixtures.py`; `fixtures/index.json` holds
expected verdicts and failure names.

Passing (13): toy `C7` non-uniform rank-2 rational code (`ρ = diag(9/25,16/25)`)
in all three representations (sparse exact); toy `C7` classical `m=3` rank-1
dense frame stored as `.npy`; baseline `C7 ⊠ C7` classical `m=10` rank-4 code
on a maximum independent set in all three representations × three arithmetics
(`exact_rational`, `float64`, `complex128`; complex cases use per-site phases
or DFT-conjugated effects/operators).

Bad (16), each with expected failure:
`bad_nonpsd_effect`, `bad_nonpsd_rho` (PSD); `bad_unequal_sums_frame`,
`bad_unequal_sums_povm` (completeness); `bad_confusable_overlap_frame`,
`bad_confusable_overlap_povm` (Gram orthogonality); `bad_wrong_shape`
(arrays_shape); `bad_dimension_mismatch` (structure); `bad_trace_unnormalized`
(trace); `bad_hash_mismatch` (array sha256); `bad_missing_array_key`
(arrays_load); `bad_dtype_mismatch` (arrays_dtype); `bad_rank_declaration`
(rank declared); `bad_rank_one_violation` (rank-one consistency);
`bad_nonhermitian_effect` (Hermitian); `bad_near_conflict_1e-9_frame`
(float Gram/completeness residual 2.5e-10 > 1e-12).

Key measured residuals (from `results/selftest_report.json`):

* all exact PASS fixtures: Gram residual exactly `0`;
* passing complex float fixtures: Gram residual `≈ 1.17e-18`, completeness
  `≈1.4e-16`, min eig `≈−1.6e-16` (within tolerance);
* `bad_confusable_overlap_frame`: exact Gram residual `1/4 = 0.25`, all other
  checks pass;
* `bad_confusable_overlap_povm`: exact Gram residual `1/16 = 0.0625`, all other
  checks pass;
* `bad_near_conflict_1e-9_frame`: float Gram residual `2.5e-10` (and
  completeness `2.5e-10`), rejected because `> 1e-12`.

Commands run (locked interpreter; CPU only; no installs; no `__pycache__`):

```bash
AGENT=runs/round1/pod6_verifier/agents/lq-p6-w04
ROOT=research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough
cd "$ROOT/$AGENT"
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_fixtures.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error selftest.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error probe_shared_povm.py
# single-manifest CLI example (exit 0 for PASS, 1 for FAIL):
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  verify_povm_code.py --manifest fixtures/pass_c7sq_m10_r4_exact_frame/manifest.json --json results/example_report.json
```

Result: `selftest.py` exits `0` —
**fixtures 29/29 matched, unit tests 24/24 passed, CLI exit codes 8/8**
(0 for PASS fixtures, 1 for FAIL fixtures). Output:
`results/selftest_stdout.txt` and `results/selftest_report.json`.

## Shared verifier probe — concrete findings

`checks/verify_lower_and_quantum.py` was **not edited**. Its own regression test
passes (`checks/test_verify_lower_and_quantum.py`: `60/60 matched; schema OK;
exit 0`; captured in `results/shared_selftest_check.txt`). Black-box probes of
its `verify_povm` (manifests/arrays in `shared_probe/`, full output in
`results/shared_povm_probe.json`) found:

1. **Accepted form is the CLMW β-operator form, not Alice POVM effects.**
   The shared checker's `effects` array is actually
   `β_i^u` (it checks `sum_u effects[i,u] = rho` and
   `effects[i,u] effects[j,v] = 0`). Valid β witnesses pass:
   classical `m=10` control (ok=True), non-uniform rank-2 toy embedded in
   `C7⊠²` (ok=True), and the beta-converted `m=10` POVM (ok=True).
2. **Concrete acceptance gap for standard POVM/state witnesses.**
   A genuine state + POVM witness `(ρ, {A_i^u})` with `∑_u A_i^u = I_D` and
   `A_i^u ρ A_j^v = 0` on `supp ρ` is rejected if the standard Alice effects
   `A_i^u` are supplied as `"effects"`: the verifier compares
   `sum_u effects = I_D` against `rho ≠ I_D` and reports
   `completeness.equal_sum_to_rho` failure. This happens for the valid toy
   non-uniform rank-2 witness (`C_alice_povm_toy_form`: failed checks
   `['completeness.equal_sum_to_rho']`, `C7⊠²`) and the valid `m=10` rank-4
   POVM (`E_alice_povm_m10_form`: same failure), while converting
   `β_i^u = ρ^{1/2}(A_i^u)^T ρ^{1/2}` makes the same witnesses pass
   (`D_toy_beta_from_alice`, `F_m10_beta_from_alice`: ok=True).
   **Fix:** state explicitly in the schema/docs that `effects` means the
   sub-normalized CLMW operators `β_i^u` (sum `= ρ`), not POVM effects; or
   accept the standard POVM form `(ρ, A_i^u)` (`∑ A_i^u = I_D`) and convert
   `A → β` internally (with support compression when `rank ρ < D`).
3. **`local_dimension` is only checked by `local_dimension ≥ rho_dim`.**
   A rank-1 `m=10` manifest declaring `local_dimension = 999` with `1×1`
   arrays passes all checks (`G_local_dimension_inflated`: ok=True). This is
   mathematically harmless for the operator certificate but the declared local
   dimension is not validated; the shared schema should document that only the
   support dimension `r = rank` is used.
4. **Rank-deficient ambient POVM gap (if the schema were to accept standard
   POVM effects):** the mathematically correct condition is on the compression
   `P A_i^u P` (`P A_i^u P ρ P A_j^v P = 0`), not the ambient product
   `A_i^u ρ A_j^v` (see derivation §3.1 for an explicit counterexample);
   `verify_povm_code.py` handles this via `C_i^u = P A_i^u P`. The shared
   β-form is unaffected because `β_i^u` already lives on the support of `ρ`.

No soundness defect was found in the shared β-operator acceptance conditions
themselves (they match the CLMW condition). The defects above are
schema/acceptance-language gaps: valid standard POVM/state witnesses are
rejected, `effects` are misnamed β operators, and the declared local dimension
is not validated.

## Limitations / non-claims

* No `m=11` witness exists in this directory; all passing fixtures are toy or
  `m=10` baselines. No claim about `α*(C7⊠²) ∈ {10,11}` is made here.
* Float mode is numerical verification to stated tolerances, not exact proof.
  Exact mode is restricted to real rational arrays stored as int64 `*_num/*_den`
  pairs; large-denominator rationals exceeding int64 are not representable in
  this schema version (a string-rational or big-int encoding could be added).
* For `frame_rank1` the canonical support form requires `local_dimension ==
  rank`; ambient `D > r` witnesses must be compressed to the support.
* Rank in float mode uses a fixed relative eigenvalue/singular-value cutoff
  `1e-9`; a legitimate witness with an eigenvalue below that relative cutoff
  would be rejected (conservative).
* `verify_povm_code.py` is a standalone prototype for Pod-6 integration; the
  shared campaign authority remains `checks/verify_lower_and_quantum.py`.
