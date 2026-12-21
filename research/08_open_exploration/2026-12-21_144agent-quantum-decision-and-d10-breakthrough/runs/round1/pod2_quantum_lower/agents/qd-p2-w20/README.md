# qd-p2-w20 — m=10 controls and shared-verifier calibration

**Agent:** `qd-p2-w20` (direct worker, Pod 2 quantum lower construction)
**Assignment:** controls and shared-verifier calibration for `alpha*(C7⊠²)=11` lower construction.
**Status:** complete calibration/controls only. **No m=11 code constructed or claimed.**
`10 <= alpha*(C7⊠²) <= 11` is unchanged. Every m=11 manifest in this directory is a
deliberately **rejected synthetic negative control**. The only accepted-through-checks
objects are exact **m=10 controls** with `status="checked_noncertificate"`,
`accepted=false`.

Pinned shared verifier: `checks/verify_lower_and_quantum.py` v1.1.0, sha256
`da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
(matches `PRIOR_STATE.md`). `--selftest`: **64/64 passed**, exit 0
(`outputs/logs/verifier_selftest.json`). All runs used
`CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`;
no installs, no git, no bytecode.

## 1. Headline numeric results

| item | result |
|---|---|
| exact m=10 rank-1 classical/projective control | `verify_ensemble` residual_metric **0.0**; verifier exit 0, `ok=true`, `accepted=false`, `status="checked_noncertificate"` |
| exact m=10 rank-7 commuting projective control (rho=I₇/7, rank-7 effects) | `verify_ensemble` residual_metric **0.0**; verifier exit 0, `ok=true`, `accepted=false`, `status="checked_noncertificate"` |
| synthetic m=11 from prior best `polished_d6` (residual 2.5093447466420672e-06) | **rejected**, exit 1; `rho.numeric_rank_equals_rank` (33 vs 36) and `orthogonality.confusable_pairs_zero` |
| synthetic m=11 from prior Gc r16 correct conjugation (residual 3.263580081073688e-05) | **rejected**, exit 1; only `orthogonality.confusable_pairs_zero` |
| synthetic m=11 from prior W05 r5 complex (residual 4.7420892310100066e-05) | **rejected**, exit 1; only `orthogonality.confusable_pairs_zero` |
| independent recomputation of six prior residuals | all six match reported values with **abs_diff = 0.0** (requirement: ≤1e-12); all `feasible_numeric_1e-12=false` |
| shared verifier acceptance count in this directory | **0** `verified_m11_code`; 2 `checked_noncertificate`; 3 synthetic m=11 `rejected` |

## 2. Shared-verifier `povm_code` acceptance semantics

Complete machine-readable record:
[`outputs/acceptance_semantics.json`](outputs/acceptance_semantics.json),
[`outputs/verifier_schema.json`](outputs/verifier_schema.json).
Source was read read-only; no verifier edits were made.

### Required fields and dispatch

Top-level `manifest_kind` (or `kind`) must be `"povm_code"`. Required fields
(per `--schema` and `verify_povm`):
`manifest_kind`, `claim_id`, `claim_type`, `graph`, `m`, `rank`,
`local_dimension`, `sites`, `data`.
`claim_id` must be a non-empty string and unique among explicit
witnesses/manifests passed in one verifier invocation (otherwise
`global.unique_id` fails). Unknown extra fields (e.g. `claim`, `notes`) are
ignored; `notes` type is not checked in the POVM path.

### `claim_type`, `m`, rank and local dimension

- `claim_type_raw.strip().lower()` must be one of `povm_m11_code`,
  `povm_control`.
- `claim.m_equals_11` (`m == 11`) is checked **only** when `claim_type ==
  "povm_m11_code"`. `m` itself must be a JSON int ≥1.
- Acceptance predicate in code:
  `accepted = ok and claim_type == "povm_m11_code" and m == 11 and _is_c7_square(graph)`.
- Therefore a `povm_control` **never** becomes accepted, even if every check
  passes; it returns `ok=true`, `accepted=false`,
  `status="checked_noncertificate"`. A `povm_m11_code` with `m != 11` fails
  `claim.m_equals_11` and is `rejected`.
- `graph` is normalized by removing spaces and replacing `\boxtimes` with
  `⊠`, then lowercasing; accepted tokens are `c7⊠c7`, `c7⊠²`, `c7⊠2`, `c7^2`,
  `c7×c7`, `c7xc7`, `c7strongc7`, `c7strongsquare`.
- `rank` must be a JSON int ≥1; `rho.shape` must be square `(r,r)` with
  `r == rank`, and `local_dimension` must be a JSON int ≥ `r` (only this lower
  bound is checked; it is not otherwise tied to `m` or the effects shape).
- **Key trap:** `rho.numeric_rank_equals_rank` counts eigenvalues of the
  symmetrized `rho` that are `> POVM_RANK_TOL = 1e-9` and requires this count
  to equal the declared `rank`. Since `rho.dim_equals_rank` also requires
  `rank == rho.shape[0]`, a valid manifest's `rho` must be numerically
  full-rank in its declared dimension. E.g. prior `polished_d6` has trace 1
  and shape 36×36 but only 33 eigenvalues >1e-9, so no declared `rank` can
  satisfy both checks simultaneously.

### `sites` order

- `sites` must be a list of exactly **49** entries; each entry a 2-list
  `[x, y]` of JSON ints with `0<=x,y<=6`; all 49 pairs distinct (a permutation
  of all C7⊠² vertices).
- Effect axis `u` (0..48) corresponds to coordinate `sites[u]`. Confusability
  of effect axes `u,v` is evaluated from `sites[u]`, `sites[v]` with cyclic
  coordinate distance ≤1 in both coordinates (including `u == v`, and both
  directions `(u,v)` and `(v,u)`); there are **441** ordered confusable pairs
  (49 diagonal + 2·196 edges).
- Canonical order used by all our files and by `common/c7sq.py`:
  `[[x,y] for x in range(7) for y in range(7)]`, i.e. `u = x*7 + y`.
- Any permutation is allowed in principle if the effect axis is permuted with
  it. Probe `reversed_sites_automorphism` (reverse the sites list without
  touching effects) still passes because that relabeling is a graph
  automorphism of C7⊠²; probe `swapped_sites_unpermuted` (swap only
  `sites[0]` and `sites[1]`) fails orthogonality. See §5.

### `data` and sha256

- `data` must be an object with non-empty `path` and declared `sha256`.
- `data.path` is resolved relative to the **manifest directory**; if not found,
  the verifier walks up at most 8 ancestor directories. Declared `data.sha256`
  must equal the SHA-256 of the actual `.npz` bytes.
- `.npz` is opened with `allow_pickle=False`; all keys are loaded. Keys can be
  overridden by `rho_key`, `effects_key`, `vectors_key` (defaults `rho`,
  `effects`, `vectors`). Extra arrays are ignored.
- If `effects` is absent and `vectors` has shape `[m,49,r]` with numeric dtype,
  effects are derived as `vectors[..., :, None] * vectors[..., None, :].conj()`.
  Otherwise explicit `effects` is required.

### Array requirements and exact tolerances

| check | requirement | tolerance |
|---|---|---|
| `rho` shape/dtype | 2-D `(r,r)`, finite numeric kind f/i/u/c | shape axis 0 = `rank`; Hermitian max abs ≤ **1e-9** |
| `rho.psd` | min eigenvalue of symmetrized `rho` | ≥ **-1e-9** |
| `rho.trace_one` | `abs(trace(rho)-1)` | ≤ **1e-9** |
| `rho.numeric_rank_equals_rank` | count eigenvalues > **1e-9** equals `rank` | exact count |
| `effects.shape` | `[m,49,r,r]` finite numeric dtype | exact shape |
| `effects.hermitian` | max abs deviation vs conjugate transpose | ≤ **1e-9** |
| `effects.psd` | min eigenvalue of every one of the `m*49` effects | ≥ **-1e-9** |
| `vectors` (optional) | shape `[m,49,r]` numeric; `gram.effects_equal_vectors_outer` max abs | ≤ **1e-12** |
| `completeness.equal_sum_to_rho` | `max_i ||sum_u effects[i,u] - rho||_F` | ≤ **1e-9** |
| `orthogonality.confusable_pairs_zero` | `max_{i<j, u~v including u=v} ||effects[i,u] @ effects[j,v]||_F` | **strictly < 1e-12** |
| `rho.local_dimension_ge_rank` | `local_dimension >= r` | exact |

Notes:
- `orthogonality` checks all ordered confusable pairs `(u,v)` for each
  `i < j`; the maximum is taken over Frobenius norms. Failure detail includes
  `residual_frobenius_max`, `residual_max_abs`, `worst={messages:[i,j],u,v}`.
- For rank>1 effects omit the `vectors` key (vectors must be rank-one outer
  products). The rank-7 control exercises this path.
- All PSD/Hermitian/completeness tests are float64 numerical checks; the
  shared verifier's `verified_m11_code` alone is not the campaign's exactness
  standard. `CERTIFICATE_FORMAT.md` / brief additionally require an exact
  algebraic/cyclotomic lift over Q(zeta7) before claiming resolution of
  `alpha*(C7⊠²)`. No such lift is produced or claimed here.

### Status/exit semantics

- Any failed check: `ok=false`, `accepted=false`, `status="rejected"`.
- All checks pass + `povm_m11_code`, `m=11`, accepted graph:
  `ok=true`, `accepted=true`, `status="verified_m11_code"`.
- All checks pass + `povm_control` (or non-acceptable claim): `ok=true`,
  `accepted=false`, `status="checked_noncertificate"`.
- CLI exit code: **0 iff `report.ok` is true** (all requested objects have
  `ok=true`); it does **not** require `accepted=true`. Thus our passing
  `povm_control` manifests exit **0** with `summary.accepted_as_certificate=0`;
  rejected synthetic m=11 manifests exit **1**.
- Strict JSON: duplicate keys and non-finite constants rejected; bool is not
  accepted as int.

## 3. Genuine exact m=10 zero-error POVM/projective controls (item 2)

Construction: take the known maximum independent 10-set of C7⊠²
`S = {(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)}`
(pairwise non-confusable; canonical site indices `u=x*7+y`:
`0,2,12,15,17,26,29,31,41,46`). The graph also admits the proper 7-coloring
`c(x,y)=x+2y mod 7` (checked in `make_controls.py`; every one of the 196
edges has different colors).

- **Rank-1 classical/projective control:**
  `rho=[[1]]`; `effects[i,u_i]=1`, all other effects 0; `vectors[i,u_i]=1`
  (so the Gram branch is exercised with residual 0). For each message
  `sum_u effects[i,u] = 1 = rho`; cross-message products are zero on all 441
  confusable ordered pairs because the ten support sites are pairwise
  non-confusable (`u_i ~ u_j` never holds for `i != j`).
- **Rank-7 commuting projective control:**
  `rho=I_7/7`; `effects[i,u_i]=rho` (full-rank PSD effect, rank 7),
  all other effects 0; no `vectors` array. Completeness
  `sum_u effects[i,u]=rho`; cross products land only at `(u_i,u_j)` which
  are non-confusable. This is an exact rational POVM, not a scalar 0/1 code.

Both have independent `verify_ensemble` residual_metric **0.0** (exact
floating-point zeros for sum residual, cross Frobenius max, hermiticity,
completeness and orthogonality), `min_eig_rho=1.0` / `1/7`, full numeric rank.
Shared verifier: both **accepted=false, ok=true, status=checked_noncertificate,
exit 0**. This is the intended control behavior, not a rejection: `claim_type
= "povm_control"` can never be accepted as a lower-bound certificate.

Files: [`outputs/controls_report.json`](outputs/controls_report.json),
`outputs/arrays/control_m10_rank{1,7}.npz`,
`outputs/manifests/control_m10_rank{1,7}.manifest.json`,
`outputs/logs/verifier_control_m10_rank{1,7}.json`.

## 4. Synthetic m=11 near-candidates rejected (item 3)

Three schema-complete `povm_m11_code` manifests were built from prior
read-only near-candidates. They pass PSD, Hermiticity, trace-1, completeness
and (except d6) numeric-rank checks; they fail only at the 1e-12
orthogonality threshold (plus the numeric-rank schema quirk for d6). All
are **synthetic negative controls**, never code claims.

| manifest | prior source | residual metric | numeric rank / dim | verifier exit | status | failed checks |
|---|---|---:|---:|---:|---|---|
| `synthetic_m11_gc_r16` | `lq-p4l-w07/.../gns_r16.npz` Gc correct conjugation | 3.263580081073688e-05 | 16 / 16 | 1 | rejected | `orthogonality.confusable_pairs_zero` |
| `synthetic_m11_w05_r5_cplx` | `lq-p4l-w05/.../r2_best_5_cplx_povm5_cplx.npz` | 4.7420892310100066e-05 | 5 / 5 | 1 | rejected | `orthogonality.confusable_pairs_zero` |
| `synthetic_m11_best_d6` | `lq-p4l-w06/.../polished_d6.npz` | 2.5093447466420672e-06 | **33 / 36** | 1 | rejected | `rho.numeric_rank_equals_rank`, `orthogonality.confusable_pairs_zero` |

Exact verifier failure details captured in
[`outputs/verifier_results_summary.json`](outputs/verifier_results_summary.json)
and each `outputs/logs/verifier_synthetic_m11_*.json`:

- `gc_r16`: `orthogonality.confusable_pairs_zero` false,
  `residual_frobenius_max=3.263580081073688e-05`,
  `residual_max_abs=1.2350681253535623e-05`, worst `{"messages":[2,5],"u":45,"v":45}`.
  All other checks true (`effects_min_eigenvalue=2.5808558192359085e-06`,
  completeness `1.1262832153490767e-16`, trace error 0.0).
- `w05_r5_cplx`: `residual_frobenius_max=4.7420892310100066e-05`,
  `residual_max_abs=2.438067517904836e-05`, worst `{"messages":[0,9],"u":3,"v":3}`.
  All other checks true (`effects_min_eigenvalue=1.825995262231901e-17`,
  completeness `7.311220463204522e-16`, trace error 0.0).
- `best_d6`: `residual_frobenius_max=2.5093447466420672e-06`,
  `residual_max_abs=4.7242117085528157e-07`, worst `{"messages":[1,6],"u":10,"v":9}`;
  `rho.numeric_rank_equals_rank` false `{"numeric_rank":33,"rank":36}`
  (`rho_min_eigenvalue=3.470691258179819e-17`, 3 eigenvalues below 1e-9).
  All other checks true (`effects_min_eigenvalue=-8.18837349159636e-19`
  within 1e-9 tolerance, completeness `4.858559427744821e-17`).

No m=11 manifest was accepted: `accepted_as_certificate=0` for all
`outputs/logs/verifier_*.json` in this directory. The smallest m=11 residual
here is the prior best `2.5093447466420672e-06`, still ~2.5e6 × above 1e-12.

## 5. Schema edge probes (verifier behavior calibration)

[`outputs/schema_edge_probes.json`](outputs/schema_edge_probes.json) and
`outputs/logs/probe_*.json` record four variants of our own m=10 rank-1
control, each in its own manifest under `outputs/probes/`:

| probe | modification | exit | status | failed checks |
|---|---|---:|---|---|
| `m11_claim_on_m10` | `claim_type="povm_m11_code"` while `m=10` | 1 | rejected | `claim.m_equals_11` only |
| `tampered_sha256` | declared `data.sha256="0"*64` | 1 | rejected | `data.sha256` only |
| `reversed_sites_automorphism` | reverse sites list only (graph automorphism) | 0 | checked_noncertificate | none |
| `swapped_sites_unpermuted` | swap sites[0],sites[1] only | 1 | rejected | `orthogonality.confusable_pairs_zero` only |

Takeaways: `claim_type` controls whether `m=11` is required and whether
acceptance is possible; sha256 is enforced on raw `.npz` bytes; the effect
axis must be aligned with `sites[u]` under the chosen labeling (a global
automorphism relabeling preserves validity, an arbitrary swap does not).

## 6. Independent recomputation of prior near-candidate residuals (item 4)

Implementation: standalone [`scripts/verify_ensemble_independent.py`](scripts/verify_ensemble_independent.py)
(no prior code imported; same metric definitions: elementwise max sum residual,
Frobenius max of `beta_i^u beta_j^v` over i<j and 441 ordered confusable pairs).
Driver: [`scripts/recompute_prior_residuals.py`](scripts/recompute_prior_residuals.py).
Output: [`outputs/prior_residual_recompute.json`](outputs/prior_residual_recompute.json).

| candidate | r | reported residual_metric | recomputed residual_metric | abs_diff | ≤1e-12? |
|---|---:|---:|---:|---:|---|
| prior best `polished_d6` (W06) | 36 | 2.5093447466420672e-06 | 2.5093447466420672e-06 | 0.0 | yes |
| prior `polished_d5` (W06) | 25 | 4.0337180148961045e-06 | 4.0337180148961045e-06 | 0.0 | yes |
| Gc r16 correct conjugation (W07 `gns_r16.npz`, rho=H0/Tr(H0), betas=G/Tr(H0)) | 16 | 3.2635800810736878e-05 | 3.2635800810736878e-05 | 0.0 | yes |
| W05 r5 complex saved (`A,lam`→rho,betas) | 5 | 4.7420892310100066e-05 | 4.7420892310100066e-05 | 0.0 | yes |
| W05 r5 real saved (`A,lam`→rho,betas) | 5 | 4.7429641238798391e-05 | 4.7429641238798391e-05 | 0.0 | yes |
| W08 improved W05 r5 complex | 5 | 3.7257820205616254e-05 | 3.7257820205616254e-05 | 0.0 | yes |

All six reported values are confirmed to far better than 1e-12 absolute
(exact float equality). `feasible_numeric_1e-12=false` for all six;
none is a code. Reported values were read from prior
`ROUND2_REPORT.json`, W05 near-candidate JSONs and W08 `SUMMARY.json`
(recorded per row in `prior_residual_recompute.json`).

## 7. Reusable manifest builder

[`scripts/manifest_builder.py`](scripts/manifest_builder.py) provides:

- `canonical_sites()` → canonical 49-vertex list;
- `save_povm_arrays(path, rho, effects=None, vectors=None, ...)` → saves
  complex128 npz (omits vectors when None) and returns shape/dtype/bytes
  receipts;
- `build_povm_manifest(claim_id=..., claim_type=..., m=..., rank=...,
  local_dimension=..., sites=..., data_path=..., manifest_dir=...)` →
  schema-complete manifest with path relative to the manifest dir and exact
  `data.sha256`;
- `write_manifest(manifest, path)`;
- `validate_manifest_basics(manifest, base_dir=...)` → local structural/sha
  preflight (shared verifier remains authority);
- CLI: `python -B -W error scripts/manifest_builder.py --selftest` (passed,
  `outputs/logs/manifest_builder_selftest.json`).

Example usage is in the module docstring and in `make_controls.py` /
`make_synthetic_m11.py`.

## 8. Explicit checklist for any future m=11 survivor

See [`SURVIVOR_CHECKLIST.md`](SURVIVOR_CHECKLIST.md). Summary: unique
`claim_id`; `claim_type="povm_m11_code"`; `m=11`; graph token; 49-site
permutation with effect axis aligned; `rho` Hermitian PSD trace 1 numerically
full rank with declared `rank == rho_dim == numeric_rank`; effects
`[11,49,r,r]` Hermitian PSD finite; vectors only for rank-one effects with
Gram error ≤1e-12; completeness Frobenius ≤1e-9; orthogonality Frobenius
strictly <1e-12 on all 441 ordered confusable pairs including `u=v`; correct
npz sha256 and relative path; run shared verifier expecting exit 0, `ok=true`,
`accepted=true`, `status="verified_m11_code"`,
`summary.accepted_as_certificate=1`; independently recompute residuals;
provide exact Q(zeta7)/algebraic lift before claiming resolution; record
hashes/logs and never label a control or near-candidate as a code.

## 9. Reproduction

From this directory (`.../agents/qd-p2-w20`):

```
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verifier_audit.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_ensemble_independent.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/recompute_prior_residuals.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_controls.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_synthetic_m11.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_verifier_checks.py
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/schema_edge_probes.py
```

Shared verifier selftest (from campaign root):
`CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --selftest`.

## 10. Honest limitations

- No m=11 zero-error POVM/projective code was found or constructed here; no
  `verified_m11_code` manifest exists in this directory.
- Controls are exact m=10 zero-error objects only; they do not move
  `alpha*(C7⊠²)` beyond the known `10` lower bound.
- Synthetic m=11 manifests are negative test fixtures built from prior
  arrays; their rejections confirm the verifier catches the nonzero
  confusable cross-products (and rank-schema issue for `polished_d6`).
- Shared verifier acceptance is float64 numerical; the campaign requires an
  exact cyclotomic lift for any real alpha* claim, not attempted here.
- All prior arrays/reports were read read-only; all new writes are under
  `runs/round1/pod2_quantum_lower/agents/qd-p2-w20/`. No Round-1 outputs of
  other new pods were read.
