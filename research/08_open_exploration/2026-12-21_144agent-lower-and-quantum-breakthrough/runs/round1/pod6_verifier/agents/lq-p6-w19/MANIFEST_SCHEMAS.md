# Pod-4 / Pod-5 manifest envelopes: w19 mock proposal vs published verifier

## Authority

The published shared verifier (`checks/verify_lower_and_quantum.py`, v1.0.0)
is authoritative. Run `--schema` for its exact interface document (captured in
`evidence/shared_schema.stdout`). This note records the envelope the mock
prototype pinned down and the mapping producers must use with the published
CLI.

## Published shared verifier (use these names)

`classify_object(obj)` reads `manifest_kind` (falling back to `kind`) and
accepts exactly `npa_degree4`, `povm_code`, `lean_module`. Witness kinds remain
`discrete_z7` and `continuous_torus` per `WITNESS_FORMAT.md`.

### Pod-4 upper: `manifest_kind: "npa_degree4"`

Required keys (published): `manifest_kind`, `claim_id`, `claim_type`, `level`,
`definition`, `solver`, `objectives`, `residuals`, `psd_min_eigenvalues`,
`dual_receipt`.

- `claim_type`: `upper` is the only accepted exclusion certificate
  (`lower`/`diagnostic` are not accepted certificates).
- `level`: must be 4.
- `solver`: `{"name": "CLARABEL", ...}` — CLARABEL-only; SCS-only rejected.
- `objectives`: `{"primal": number, "dual": number}`.
- `residuals`: non-empty object of non-negative numeric residuals, each <= 1e-6.
- `psd_min_eigenvalues`: non-empty object name -> min eigenvalue >= -1e-7.
- `dual_receipt`: `{"threshold": 11.0, "margin": positive,
  "claimed_dual_objective": number, "claimed_min_eigenvalue": number,
  "matrices": [{"path","sha256","shape","dtype","key"?,"min_eigenvalue"?}]}`
  or `{"eigenvalues": [...]}`. Acceptance: threshold - dual >= 1e-6 with
  verified PSD eigenvalue receipt.
- Solver status/primal/dual residual fields from `WITNESS_FORMAT.md` map into
  the above objects (`objectives`, `residuals`, `psd_min_eigenvalues`,
  `solver`, `dual_receipt`).

### Pod-4 lower: `manifest_kind: "povm_code"`

Required keys: `manifest_kind`, `claim_id`, `claim_type`, `graph`, `m`, `rank`,
`local_dimension`, `sites`, `data`.

- `claim_type`: `povm_m11_code` (accepted) or `povm_control`; only
  `povm_m11_code` with `m=11` on `C7⊠²` is accepted.
- `sites`: all 49 vertices `[[x,y], ...]` of `C7 ⊠ C7` in effect-axis order.
- `data`: `{"path": "arrays.npz", "sha256": ..., "rho_key": "rho",
  "effects_key": "effects", "vectors_key": "vectors"}`.
- Arrays: `rho` `(r,r)` Hermitian PSD trace 1, rank `r`; `effects`
  `(m,49,r,r)` Hermitian PSD; optional `vectors` `(m,49,r)` rank-one with
  `effects = w w^H`. Tolerances: Hermitian/PSD 1e-9, completeness 1e-9, Gram
  1e-12, orthogonality 1e-12, trace 1e-9.

### Pod-5 Lean: `manifest_kind: "lean_module"`

Required keys: `manifest_kind`, `claim_id`, `files`, `lean`, `axioms`.

- `files`: `[{"path": "*.lean", "sha256": ..., "declarations": ["name", ...]}]`.
- `lean`: `{"version": "4.32.2", "exit_code": 0,
  "stdout_path"|"log_path"|"print_axioms_output": ...,
  "command": [...] optional for --rerun-lean}`.
- `axioms`: `{declaration: [axiom names]}` matching parsed `#print axioms`
  output. Allowed set strictly `{propext, Classical.choice, Quot.sound}`.
- Static scan rejects `sorry`, `admit`, `axiom`, `native_decide` (comment/
  string-aware), requires sha256 match, exit code 0, Lean version 4.32.2.
- `--rerun-lean` re-executes `lean.command` and parses fresh `#print axioms`.

## Mock envelope (contract prototype; not used by the published verifier)

The mock used a simpler single-envelope shape to exercise structural checks:
`kind: "pod4_quantum_manifest"` with `half: "upper"|"lower"` and fields
`claim`, `definition` (`npa_level`, `moment_basis`, `localizers`),
`solver_receipt`, `dual_eigenvalue_receipt` (upper) or `code`
(`m`, `rank`, `local_dimension`, `site_list`, `effects`, `residuals`) plus
`arrays`, `verifier_script` (lower); and `kind: "pod5_lean"` with `modules`
entries containing `path`, `sha256`, `compile_log`, `compile_ok`,
`axioms_log`, `axioms`, `sorry_count`.

Its checks are envelope-level only (presence/type/finite-number checks,
sha256 of declared array/source files, static `sorry|admit` token scan,
`#print axioms` bracket parsing, subset of allowed axioms). Mapping to the
published verifier: `pod4_upper` -> `npa_degree4` with `claim_type: upper`;
`pod4_lower` -> `povm_code` with `claim_type: povm_m11_code`; `pod5_lean` ->
`lean_module`. Pod producers should emit the published form.
