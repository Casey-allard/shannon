# Exact rational PSD / Farkas certificate format (`rational_farkas`)

Owner: Pod 6 (`qd-pod6`). Verifier: `checks/verify_rational_farkas.py` v1.1.0.
Run `checks/verify_rational_farkas.py --schema` for the machine-readable
interface. This document is the human-readable companion.

**No floats are used to check a certificate.** Every number is an exact
rational (`fractions.Fraction` / Python big integers), PSD is decided by exact
rational symmetric Gaussian elimination, and the Farkas identity/objective sign
is checked by exact rational arithmetic. A CLARABEL/float solve may *locate* a
certificate, but only the exact rational object below is a proof.

## 1. What a `rational_farkas` manifest certifies

An exact rational semidefinite feasibility problem in the form

```
variables : symmetric PSD blocks X_b  (b in blocks; size n_b x n_b)
            plus free scalar variables z_v (v in free_variables)
equations : for k = 0..L-1
    sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k
    where C_{b,k} is symmetric rational n_b x n_b,
          <C, X> := sum_{i,j} C[i][j] X[i][j]  (full Frobenius sum).
```

### Mode A — infeasibility / exclusion (`certificate.kind = "infeasibility_farkas"`)

Certificate data: multipliers `y in Q^L` obtained as

```
y_full = reconstruction.map @ reconstruction.reduced_y      (exact rational)
```

Acceptance requires, exactly over Q:

1. **PSD slack**: for every block `b`,
   `S_b := sum_k y_full[k] * C_{b,k}` is positive semidefinite.
2. **Free-variable stationarity**: for every free variable `v`,
   `sum_k y_full[k] * F_{v,k} = 0`.
3. **Negative dual objective**: `obj := sum_k y_full[k] * rhs_k < 0`
   (strictly; the exact margin is `-obj > 0`).

Proof: multiply each equality by `y_k` and sum. For any feasible `(X, z)`:
`0 <= sum_b <S_b, X_b> = sum_k y_k rhs_k = obj < 0`, contradiction.

Optionally the manifest may also state `certificate.y` (full vector); it must
equal `map @ reduced_y` exactly. Optional `claimed_dual_objective` must equal
`obj`; optional `claimed_margin` must equal `-obj` and be positive.

Optional explicit PSD factorization per block (`certificate.psd_factors`):
must have exactly one entry per block, and each entry is either

- `{"weights": [w_j >= 0], "vectors": [[v_{j,0}, ..., v_{j,n-1}], ...]}`
  checked to satisfy `S_b = sum_j w_j v_j v_j^T`, or
- `{"L": [[...]], "D": [d_i >= 0]}` (any rational `n x n` `L`, length-`n` `D`)
  checked to satisfy `S_b = L diag(D) L^T`.

Even when a factorization is supplied, the independent exact elimination PSD
test is also run.

### Mode B — feasibility (`certificate.kind = "feasibility_primal"`)

`certificate.blocks` maps every block name to a symmetric rational matrix
`X_b`; every block must be exactly PSD, optional `certificate.free_values`
(default `[]`) is a rational vector of length = number of free variables, and
every one of the `L` equations must hold exactly. A primal feasible point is a
certificate of feasibility, not of exclusion; `claim_type` then is
`feasibility_certificate`.

### `claim_type`

`exclusion_certificate` is accepted only with `infeasibility_farkas`;
`feasibility_certificate` only with `feasibility_primal`; `diagnostic` checks
the algebra but is never `accepted`. `accepted` is true iff `ok` and the claim
type matches the certificate kind.

## 2. Manifest shape

```json
{
  "manifest_kind": "rational_farkas",
  "claim_id": "string",
  "claim_type": "exclusion_certificate | feasibility_certificate | diagnostic",
  "system": { ...system object... }  OR  {"path": "system.json", "sha256": "<raw file sha256 hex64>"},
  "certificate": {
    "kind": "infeasibility_farkas",
    "y": ["optional full y, must equal map @ reduced_y"],
    "claimed_dual_objective": "-1",
    "claimed_margin": "1",
    "psd_factors": { "block_name": {"weights": ["1"], "vectors": [["1"]]} }
  },
  "reconstruction": {
    "map": [[1]],
    "reduced_y": [-1],
    "system_sha256": "<canonical sha256 of system object>",
    "blocks_sha256": "<canonical sha256 of system.psd_blocks>",
    "equations_sha256": "<canonical sha256 of {rhs, free_variables}>"
  }
}
```

### System object

```json
{
  "psd_blocks": [
    {"name": "M0", "size": 2,
     "constraint_coeffs": [ C_0, C_1, ... ]}   // L symmetric rational matrices, each n x n
  ],
  "rhs": [b_0, ..., b_{L-1}],                    // non-empty rational vector
  "free_variables": [                            // may be []
    {"name": "z0", "coeffs": [F_0, ..., F_{L-1}]}
    // OR sparse: {"name": "y0", "sparse": [[k, rational], ...]} (0 <= k < L, unique)
  ]
}
```

Requirements (all fail closed): non-empty `psd_blocks`, unique non-empty block
names, positive integer `size`, each `constraint_coeffs` has length `L`, every
matrix square/symmetric/rational; `rhs` non-empty rational list; each free
variable has unique non-empty name and `coeffs` length `L`.

**Sparse coefficients.** Each symmetric `C_{b,k}` may alternatively be encoded
as `{"sparse": [[i, j, rational], ...]}` with `0 <= i <= j < size`, no duplicate
`(i,j)`, unspecified entries zero, and the entry setting both `M[i][j]` and
`M[j][i]` (symmetry by construction). This keeps large sparse full systems
tractable. Dense matrices are still accepted.

**Inequalities.** Linear inequalities are encoded by adding a 1x1 PSD slack
block for each inequality (`<C,X> + s = rhs`, `s >= 0`); the Farkas dual then
forces the corresponding multiplier to be >= 0 through PSD of that 1x1 slack.
No separate inequality syntax is needed.

**Scope of `accepted`.** It proves infeasibility of the manifest-supplied exact
system only. The verifier does not know that the supplied `system` is the
C7⊠C7 degree-4 moment/localizer model; Pod-6 audit binds the system to the full
degree-4 model by inspecting the generating scripts/report, and `target`/`source`
metadata are optional and not validated. Likewise `reduced_system` is parsed and
hash-checked but the symmetry-reduction derivation itself is audited separately;
the Farkas check is run entirely on the full `system` (sound). Float tokens are
rejected at every rational parse site (certificate/system data); arbitrary
unused metadata is not interpreted.

### Rational encoding

A rational is a JSON integer (not bool) or a JSON string matching
`^[+-]?[0-9]+(/[0-9]+)?$` with a strictly positive denominator. Floats,
exponents (`1e3`), booleans, `null`, `0/0`, `1/0`, `1/-2` and whitespace are
rejected. Rationals are canonicalised via `Fraction` only for output.

### Reconstruction map and hashes (required)

`reconstruction.map` has `L` rows (the full system equation count) and `R`
columns; `reduced_y` has length `R`. `y_full = map @ reduced_y`. For an
unreduced system use the identity map (`R = L`, `map = I_L`, `reduced_y = y`).

Canonical hash function: SHA-256 of

```python
json.dumps(obj, sort_keys=True, separators=(",", ":"),
           ensure_ascii=True, allow_nan=False).encode("utf-8")
```

- `system_sha256` = canonical hash of the whole system object.
- `blocks_sha256` = canonical hash of `system["psd_blocks"]`.
- `equations_sha256` = canonical hash of
  `{"rhs": system["rhs"], "free_variables": system["free_variables"]}`.
- `reduced_system_sha256`: if `reduced_system` is supplied (validated as a
  system too), its `system_sha256` must be declared and match.

Print these hashes for a system file with:

```
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_rational_farkas.py --hash-system SYSTEM.json
```

## 3. Exact PSD decision

`symmetric_psd_evidence(M)` runs exact rational symmetric elimination on `M`:
for each remaining index `i`,

- if `M[i][i] < 0` -> non-PSD (negative diagonal);
- if `M[i][i] == 0`: PSD requires the entire remaining row `i` to be zero;
  a non-zero off-diagonal -> non-PSD;
- if `M[i][i] > 0`: subtract the rank-one Schur complement
  `(M[:,i] M[i,:]) / M[i][i]` and continue.

If no failure occurs the matrix is PSD (for singular PSD matrices zero pivots
are skipped only when the remaining row is exactly zero). This is an exact
congruence argument; no eigenvalues are approximated.

## 4. CLI and outputs

```
verify_rational_farkas.py --selftest
verify_rational_farkas.py --manifest PATH [--manifest PATH ...]
verify_rational_farkas.py --scan-dir DIR [--scan-dir DIR ...]
verify_rational_farkas.py --hash-system SYSTEM.json
verify_rational_farkas.py --schema
... [--json-out PATH]
```

Output is one deterministic JSON report (sorted keys). Each result has `ok`,
`accepted`, `checks` (`name/ok/detail`), `failed_checks`, `summary` (exact
`dual_objective`/`margin` strings, structural counts, `y_full_sha256`,
`accepted...`), and `system_hashes`. Exit code 0 iff everything passes, 1 on
any failed check, 2 on CLI usage errors.

## 4b. Large sparse systems (v1.1.0)

Constraint coefficient matrices encoded as `{"sparse": [[i, j, rational], ...]}`
are kept sparse internally (never densified); PSD slack accumulation and
feasibility equation accumulation iterate only nonzero entries.  Free-variable
coefficient vectors may be encoded densely (`coeffs`) or sparsely
(`sparse: [[k, rational], ...]`).  Certificate PSD blocks may be dense or
sparse (sparse ones are densified only for their own exact PSD test).  For a
feasibility-primal-only manifest the required reconstruction may use
`R = 0`: `map` = list of `L` empty lists, `reduced_y = []` (accepted; see
w07 reference edge case).  This makes Pod-1's dual-feasibility form (32 dual
slack PSD blocks + 44 1x1 lambda blocks + 749 free equation multipliers,
4958 equations) practical without a huge L x L map.

## 5. Self-tests

`--selftest` creates temporary fixtures (outside the repo, in a
`tempfile.TemporaryDirectory`) and runs 50 manifest cases plus direct rational
parser and PSD-decision unit tests and an exhaustive exact 3x3 PSD cross-check
vs the principal-minor criterion over entries {-1,0,1} (729/729). It covers accepted valid Farkas/feasibility
certificates (including reduced maps, explicit factorization, 2x2 PSD blocks,
free variables), and intentional rejections: zero/positive dual objective,
non-PSD slack, free-variable non-stationarity, objective/margin/full-y
mismatches, bad PSD factors, incomplete factors, hash mismatches, map dimension
mismatches, missing reconstruction, non-symmetric matrices, floats/bool/wrong
denominator, claim-type mismatch, wrong primal, non-PSD primal, empty
equations, duplicate blocks, duplicate JSON keys, NaN, malformed JSON,
external reference hash mismatch and missing referenced file.

Run (pinned environment):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_rational_farkas.py --selftest
```

## 6. How Pod 1 should produce a certificate

1. Solve the symmetry-reduced SDP (CLARABEL/high precision). Extract dual
   multipliers in the reduced basis.
2. Rationalise them exactly (scale by the common denominator; verify exact
   rational PSD slack `S_b = sum_k y_k C_{b,k}` by the exact elimination above,
   not by float eigen-min). If rounding breaks PSD, increase rational precision
   or use an explicit rational PSD factorization / interval-to-rational repair.
3. Build the full-symmetry system object (`psd_blocks`, `rhs`,
   `free_variables`) and the linear reconstruction map `map` from reduced
   multipliers to full multipliers; compute the three canonical hashes with
   `--hash-system`.
4. Write the manifest with `claim_type: "exclusion_certificate"`,
   `certificate.kind: "infeasibility_farkas"`, and run the verifier. Only a
   result with `ok: true, accepted: true` is an exact exclusion certificate.
   A `diagnostic` or float-only manifest is not accepted as a proof.
5. Keep the standalone manifest + system files + verifier output in the Pod-1
   run directory; Pod 6 will re-run the verifier fresh at `SYNC_01`.
