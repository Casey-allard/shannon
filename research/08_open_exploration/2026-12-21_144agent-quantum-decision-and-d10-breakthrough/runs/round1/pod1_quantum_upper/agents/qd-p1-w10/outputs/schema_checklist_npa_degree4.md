# `npa_degree4` manifest — field checklist (verifier v1.1.0)

Machine-readable: `outputs/schema_checklist_npa_degree4.json`. Source:
`checks/verify_lower_and_quantum.py --schema` + `verify_npa()` lines 1026–1292
(sha256 `da0a578…a2764d`).

## Required fields and exact rules

| field | rule | check names |
|---|---|---|
| `manifest_kind` | exactly `npa_degree4` | `schema.manifest_kind` |
| `claim_id` | non-empty string | `schema.claim_id` |
| `claim_type` | `upper` / `lower` / `diagnostic`; **only `upper` can be accepted** | `schema.claim_type` |
| `level` | JSON int `4`; all present aliases (`npa_level`, `degree`, `moment_degree`, `definition.{moment_degree,degree,npa_degree,level}`) must also be int 4 | `degree.level_4`, `degree.all_level_fields_consistent_4` |
| `definition` | non-empty string/object/list (or `moment_basis`+`localizers`) | `schema.definition` |
| `solver` | all extracted solver names must normalise to exactly `["CLARABEL"]`; `scs_only`/`only_scs` flags false | `solver.clarabel_only` |
| `solver.status` | (or top-level `solver_status`) ∈ {`optimal`,`optimal_inaccurate`,`solved`} | `solver.status_decisive` |
| `objectives` | finite `primal`,`dual`; `|p−d| ≤ 1e−6·max(1,|p|,|d|)`; optional `gap` must match | `objectives.*` |
| `residuals` | non-empty dict; every leaf finite numeric in `[0,1e−6]`; keys must include token `primal` and token `dual`/`duality` (one key `primal_dual_gap` supplies both) | `residuals.entries_numeric`, `.primal_and_dual_present`, `.bounded` |
| `psd_min_eigenvalues` | non-empty name→finite number, each `≥ −1e−7` | `psd.entries_numeric`, `psd.min_eigenvalues_bounded` |
| `dual_receipt` | required for `upper`; dict with `threshold` (default 11.0), `margin = threshold − dual ≥ 1e−6`, optional claimed values that must match, and eigenvalue data | `dual_receipt.*` |

### `dual_receipt` data

At least one of:

- `matrices`: list of `{path, sha256, shape:[r,c] ints, optional dtype, key, name, min_eigenvalue}`.
  Path relative to the manifest dir; `.npy`/`.npz` (key if >1 array); load
  `allow_pickle=False`; 2-D; numeric dtype; finite; Hermitian
  `max|M−M^H| ≤ 1e−9`; min eigenvalue `≥ −1e−7`; optional `min_eigenvalue` must
  match. Checks: `entry, path, exists, sha256, ndim, numeric_dtype, shape,
  dtype, finite, hermitian, psd, min_eigenvalue_match`.
- `eigenvalues` (alias `dual_eigenvalues`): non-empty numeric list, min
  `≥ −1e−7`. An eigenvalue-only list carries no matrix/hash/PSD proof.

Threshold is free and `margin ≥ 1e−6` is only arithmetic: a p = τ(A_a)-scale
dual (≈ 0.02) passes `11 − dual ≥ 1e−6` without bounding α*. The verifier does
**not** bind matrices to the SDP affine data and does not know the model is
C7⊠². For an honest α* ≤ 10 exclusion the manifest must carry
`claimed_bound ≤ 10` and the exact certificate + semantics argument
(`rational_farkas` + Pod-6 audit).

### Honest mapping used by `build_pod1_manifest.py`

For a homogeneous Farkas ray (`c = 0`, `D < 0`), the ray is scaled by
`2^−k` so `|D_scaled| ≤ 1e−8`; `objectives = {primal: 0.0, dual: D_scaled}`,
`claimed_bound = 10.0`, `margin = 11 − D_scaled`. The exact unscaled and scaled
constants are recorded in `exact_check_report.json` / `exact_certificate`.

## Pitfalls

- `solver.status = "PrimalInfeasible"` (a natural CLARABEL status for an
  infeasibility ray) is **not** in the accepted set — report a run that solved
  a bounded/normalised problem to optimality, or agree the convention with
  Pod 6/root.
- Strict JSON: duplicate keys, NaN/Inf, bool-as-number rejected.
- Unknown extra top-level keys are ignored, so exact-certificate references can
  be attached safely.
