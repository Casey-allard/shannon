# `rational_farkas` manifest — field checklist (Pod-6 verifier v1.0.1)

Machine-readable: `outputs/schema_checklist_rational_farkas.json`. Sources:
`checks/verify_rational_farkas.py --schema`; human doc
`runs/round1/pod6_audit/RATIONAL_FARKAS_FORMAT.md`; Pod-6 selftest passed in
pinned env. Pod 6 is still evolving the file — re-dump `--schema` before final
submission.

## Exact rational conic feasibility system

```
variables : symmetric PSD blocks X_b (size n_b) + free scalar variables z_v
equations : sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k ,  k = 0..L-1
            <C,X> = full Frobenius sum_{i,j} C_ij X_ij
```

Every number is a JSON integer or rational string `^[+-]?[0-9]+(/[0-9]+)?$`
(positive denominator). Floats/bools/exponents rejected. Each symmetric
`C_{b,k}` is a dense n×n list **or** `{"sparse": [[i,j,rational],…]}` with
`0 ≤ i ≤ j < n`, no duplicates; sparse entry sets both `M[i][j]` and
`M[j][i]`.

## Top-level manifest

| field | rule |
|---|---|
| `manifest_kind` | `"rational_farkas"` |
| `claim_id` | non-empty string |
| `claim_type` | `exclusion_certificate` ⟺ cert kind `infeasibility_farkas`; `feasibility_certificate` ⟺ `feasibility_primal`; `diagnostic` (ok may be true, `accepted` always false) |
| `system` | inline object or `{"path":"system.json","sha256":"<raw hex64>"}`; fields `psd_blocks` (non-empty list of `{name,size,constraint_coeffs}` with `len==L`), `rhs` (non-empty rational list), `free_variables` (list of `{name,coeffs}` length L) |
| `certificate` | see below |
| `reconstruction` | `map` (L×R rational matrix), `reduced_y` (length R), `system_sha256`, `blocks_sha256`, `equations_sha256`; `y_full = map @ reduced_y` |

Canonical hashes = SHA-256 of
`json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=True, allow_nan=False)`.

- `system_sha256` = hash of whole system object
- `blocks_sha256` = hash of `system.psd_blocks`
- `equations_sha256` = hash of `{"rhs": system.rhs, "free_variables": system.free_variables}`

## Certificate kinds

- **`infeasibility_farkas`** (exclusion): certificate needs only `kind`;
  optional `y` (must equal `map @ reduced_y`), `claimed_dual_objective`
  (`= Σ y_k rhs_k`), `claimed_margin` (`= −Σ y_k rhs_k > 0`), `psd_factors`
  (`{block: {weights,vectors}}` or `{block: {L,D}}` with `S_b = Σ w v vᵀ` or
  `L diag(D) Lᵀ`). Acceptance: for every block `S_b = Σ_k y_k C_{b,k}` exact
  PSD via rational symmetric Gaussian elimination; for every free variable
  `Σ_k y_k F_{v,k} = 0`; `Σ_k y_k rhs_k < 0` strictly.
- **`feasibility_primal`** (feasibility): `blocks` must map **every** system
  block name to a symmetric rational PSD matrix; optional `free_values`
  (length = #free variables). Every equation must hold exactly. This is a
  feasibility certificate, **not** an exclusion.

## Encoding the C7 K-lift SDP

Convention: `max c^T x` s.t. `A_eq x = b_eq`, `A_ineq x ≤ b_ineq`,
`S_k(x) = S0_k + Σ_i x_i S_ik ⪰ 0` (plain symmetric rational matrices),
dual `y` free, `z ≥ 0`, `Z_k ⪰ 0` with
`A_eq^T y + A_ineq^T z − Σ_k ⟨Z_k, S_ik⟩_F = c`,
`D = y^T b_eq + z^T b_ineq + Σ_k ⟨Z_k, S0_k⟩_F`; then `c^T x ≤ D`.
For `c = 0`, `D < 0` proves infeasibility.

- **Encoding A (native `infeasibility_farkas`)**: PSD blocks `X_k = S_k(x)` +
  1×1 inequality slack blocks; free variables `x_i`; per-entry linking
  equations `X_k[a,b] − Σ_i (S_ik)_ab x_i = (S0_k)_ab`. L = r_eq + r_ineq +
  Σ d_k(d_k+1)/2. `y_full` = `[y_eq, z, y_psd]` with
  `y_psd[(a,b)] = Z[a,a]` (a=b) or `2 Z[a,b]` (a<b). Accepted as
  `exclusion_certificate`. **Size warning:** `free_variables[*].coeffs` are
  dense length-L arrays → the m=11 K-lift (n≈4,957, L≈19,593) is ~97M
  rationals in JSON. Compact only for small systems; ask Pod 6 for sparse
  free-variable coeffs before using at full scale.
- **Encoding B (compact `feasibility_primal` over the DUAL system)**: PSD
  blocks `Z_k` + 1×1 blocks `X_j = z_j`; free variables `y_r`; L = n+1:
  `−Σ_k ⟨S_ik, Z_k⟩ + Σ_j A_ineq[j,i] X_j + Σ_r A_eq[r,i] y_r = c_i`, and
  normalization `−D = rhs_norm > 0`. Certificate `blocks` = dense rational
  `Z_k` and `[[z_j]]`, `free_values` = `y`. A feasible point is exactly a
  dual-feasible Farkas witness ⇒ exclusion if `c = 0`, `rhs_norm > 0`.
  Pod-6 returns `accepted=true` with `claim_type: feasibility_certificate`;
  the exclusion semantics must be stated/audited separately. Sparse and
  practical at n≈4,378 (~11 MB system at bits=24), though the current Pod-6
  verifier materialises each sparse `C_{b,k}` as a dense matrix and is slow
  on 22×4379 matrices.

## What Pod-6 acceptance still needs for an exclusion

1. Exact rational `(y, z, Z_k)` in **plain symmetric rational coordinates**
   (CLARABEL svec dual gives `Z_ij = z_ij/√2`, irrational off-diagonals →
   rationalisation + exact stationarity correction/PSD repair required).
2. Exact stationarity zero, exact PSD slacks, `z ≥ 0`, `D < 0` for `c = 0`
   (or `D ≤ 0` for a `p = τ(A_a)`-type objective with `p > 0` on protocols).
3. Audited reconstruction binding the supplied system to the full degree-4
   clique-localizer/NPA model (verifier checks the supplied system only).
4. Matching `claim_type`/certificate kind, matching canonical hashes, fresh
   Pod-6 rerun at sync.

## Pod-1 Round-1 honest status

**No exclusion certificate exists for the K-lift.** SCS diagnostics on the
tightened K-lift indicate feasibility near `p ≈ 1/49` (`p ≈ 0.020408`, min
PSD eig ≈ −6e−5, residuals ≈ 3e−5); CLARABEL produced no decisive optimum.
The package in `outputs/pod1_diagnostic_package/` is a diagnostic record only.
