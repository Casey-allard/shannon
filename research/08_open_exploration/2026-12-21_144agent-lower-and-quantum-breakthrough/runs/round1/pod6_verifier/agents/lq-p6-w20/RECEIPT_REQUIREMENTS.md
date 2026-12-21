# Requirements for a valid dual-eigenvalue / solver receipt

Version 0.1 — derived from the w20 synthetic CLARABEL fixtures.
Applies to machine-readable SDP receipts (Pod-4 upper/lower evidence and the
`checks/verify_lower_and_quantum.py` self-tests). The toy fixture here is
synthetic; the requirements below are about **receipt validity**, not about
whether a claimed NPA level or quantum statement is mathematically sufficient.

---

## 1. Formal setting and sign convention

A receipt must state the primal/dual pair it solves. For the multi-block form
used in the fixtures:

```text
Primal (maximize):   p* = max  sum_k <C_k, X_k>
                     s.t.   X_k symmetric PSD for every block k,
                            <A_i, X> = b_i          (i = 1..m)

Dual   (minimize):   d* = min  b^T y
                     s.t.   S_k := sum_i y_i A_{i,k} - C_k
                                symmetric PSD for every block k.
```

`<A,B> = Tr(A B)`, and `A_{i,k}` is the k-th block of `A_i`. The sign
convention is **essential**:

```text
S_k = sum_i y_i A_{i,k} - C_k    (PSD at dual feasibility)
```

With this convention `S_k >= 0` and `X_k >= 0` give
`<C, X> = sum_i y_i <A_i, X> - <S, X> <= b^T y` (weak duality). Flipping the
sign of `S` (using `C - sum y A`) produces a negative semidefinite matrix and
must be rejected, even though `y` and the dual objective are unchanged.
Equivalently, for a primal **minimization** with `S = C - sum y A >= 0`, the
manifest must state that convention explicitly; a verifier must not guess.

For an NPA-style exclusion receipt the primal feasibility problem has no
objective; see §7.

---

## 2. Required machine-readable content

A receipt manifest MUST contain:

1. **Identity / schema**
   - `schema`, `kind`, unique `receipt_id`;
   - `synthetic` boolean and a non-empty `claim_scope` (a synthetic fixture must
     say so and must not be cited as quantum/`Theta(C7)` evidence);
   - `solver` block;
   - `problem`, `primal`, `dual`, `certificate`, `hashes` blocks.
2. **Solver provenance** — see §3.
3. **Problem definition**
   - `sense` (`maximize`/`minimize`), block ids/roles/sizes in `block_order`;
     for NPA receipts: exact NPA level, monomial/moment basis, localizer list,
     and the support/zero-pattern assumptions;
   - objective block matrices `C_k`;
   - every constraint `A_i` (explicit symmetric matrices or a documented
     sparse/basis encoding) and right-hand side `b_i`;
   - the dual sign convention.
4. **Primal certificate**
   - every block `X_k` as explicit numeric data;
   - per-block minimum eigenvalues and all-block minimum;
   - equality residual (per constraint and maximum absolute);
   - symmetry residual and objective `p = sum_k <C_k, X_k>`.
5. **Dual certificate / dual-eigenvalue receipt**
   - multipliers `y` in the stated constraint order (length `m`);
   - every dual slack block `S_k` explicitly;
   - per-block minimum eigenvalues and all-block minimum;
   - consistency residual `max_k ||S_k - (sum_i y_i A_{i,k} - C_k)||_max`;
   - symmetry residual and dual objective `d = b^T y`.
6. **Certificate summary**
   - `claimed_bound` (the certified value), recomputed primal and dual
     objectives, absolute/relative duality gap, and the min-eigenvalue margins.
7. **Integrity hashes**
   - canonical SHA-256 of `block_order`, `C_k`, constraints, `X_k`, `y`, `S_k`
     (plus array-file hashes when `.npy/.npz` is used).

All numeric arrays must be finite. Missing blocks, wrong shapes, non-symmetric
`C_k`/`X_k`/`S_k`, or wrong `y` length are rejection reasons, not warnings.

---

## 3. Solver provenance — CLARABEL required, no SCS-only claims

- `solver.name` MUST normalise to `CLARABEL`.
- `solver.status` MUST normalise to `optimal` (the raw solver status string and
  iterations should be recorded).
- `solver.version` (CLARABEL version) and the CVXPY/Python versions MUST be
  recorded; `cvxpy_solver_name`, when present, must also be `CLARABEL`.
- A manifest whose label is SCS, or whose flags say `scs_only: true` /
  `is_clarabel: false`, is **rejected** (`solver_not_clarabel`), regardless of
  how good the numbers look. A receipt cannot be produced by SCS and
  re-labelled CLARABEL; the recorded primal/dual arrays must be the CLARABEL
  run's arrays.
- SCS may appear only as a diagnostic cross-check alongside a complete
  CLARABEL receipt, never as the sole evidence.
- Record the tolerance options passed to CLARABEL; tightening them to ~1e-10
  (as in the w20 fixture) gives residuals well inside the acceptance bounds.

---

## 4. Primal acceptance conditions

For every block `k`:

```text
X_k = X_k^T,   max |X_k - X_k^T| <= 1e-10
lambda_min((X_k + X_k^T)/2) >= -1e-7
```

and for every constraint `i`:

```text
max_i | <A_i, X> - b_i | <= 1e-6
```

The reported primal objective must equal the recomputation
`p = sum_k sum_{ab} C_k[a,b] X_k[a,b]` to `1e-8`.

---

## 5. Dual-eigenvalue receipt — acceptance conditions

This is the core of the "dual-eigenvalue receipt". Given stored `y` and `S_k`:

1. **Shape / symmetry / finiteness**: `len(y) = m`; each `S_k` has the block
   shape; `max |S_k - S_k^T| <= 1e-10`; all entries finite.
2. **Consistency with the problem data**:

   ```text
   R_dual := max_k max_{a,b} | S_k[a,b] - (sum_i y_i A_{i,k}[a,b] - C_k[a,b]) |
   R_dual <= 1e-6
   ```

   A receipt that stores a matrix differing from the one its multipliers
   generate is rejected, even if the stored matrix is PSD.
3. **Eigenvalue (PSD) certificate**:

   ```text
   lambda_min((S_k + S_k^T)/2) >= -1e-7   for every block k.
   ```

   Report per-block minima and the all-block minimum. Optimal dual slacks are
   typically singular (complementary slackness with a boundary primal optimum),
   so a small negative value within `-1e-7` is accepted; a materially negative
   eigenvalue (e.g. `-1/2`) is rejected (`dual_not_psd`). Do **not** require
   strictly positive eigenvalues for a PSD receipt. If a claim needs a strictly
   positive margin `gamma > 0`, record and check `lambda_min >= gamma` with
   `gamma` justified from conditioning; that is a stronger, separate claim.
4. **Dual objective**:

   ```text
   d = b^T y  (recomputed; must be finite)
   ```

   The reported `dual.objective` must match `d` to `1e-8`.
5. **Claimed bound**: `certificate.claimed_bound` must equal the recomputed
   dual objective `d` (equivalently the certified bound) to `1e-6`. For a
   maximization, a dual-feasible `y` certifies `p* <= d`; claiming a tighter
   (smaller) number than `d` without its own certificate is rejected.
6. **Primal–dual gap**: with the recomputed primal and dual objectives,

   ```text
   |d - p| <= 1e-6       (weak duality gives d - p >= 0 up to rounding)
   ```

   This step turns primal/dual feasibility into an exact optimal-value
   certificate: `p <= p* <= d` with `p` and `d` equal within tolerance.
7. **Reported diagnostics**: every reported objective, per-block/all-block
   minimum eigenvalue, and residual must match the verifier's independent
   recomputation to `1e-8`. A receipt whose self-reported numbers disagree with
   its own arrays is rejected (`reported_*_mismatch`).
8. **Hashes**: canonical SHA-256 hashes of the stored arrays must match the
   manifest's `hashes` block (`hash_mismatch` otherwise).

### Thresholds (fixed by the checker; never read from the manifest)

| Quantity | Tolerance | Reason code on failure |
|---|---:|---|
| PSD min eigenvalue (primal and dual) | `-1e-7` | `primal_not_psd`, `dual_not_psd` |
| Primal equality residual `max_i |<A_i,X>-b_i|` | `1e-6` | `primal_affine_residual_too_large` |
| Dual consistency residual | `1e-6` | `dual_consistency_residual_too_large` |
| Absolute duality gap | `1e-6` | `duality_gap_too_large` |
| Symmetry residual | `1e-10` | `primal_not_symmetric`, `dual_not_symmetric` |
| Reported value vs recomputation | `1e-8` | `reported_*_mismatch`, `reported_min_eigenvalue_mismatch`, `reported_residual_mismatch` |
| Claimed bound vs recomputed dual objective | `1e-6` | `claimed_bound_mismatch` |
| Solver identity / status / version | exact `CLARABEL` / `optimal` / non-empty | `solver_not_clarabel`, `solver_status_not_optimal`, `solver_version_missing` |

These thresholds are for well-conditioned toy/NPA blocks; if a production SDP
is badly scaled, record the scaling and argue the tolerance choice explicitly
instead of silently loosening it.

### What a floating-point receipt proves

A float receipt with all the above checks is a **numerical feasibility
certificate**: the dual bound holds up to the stated residual/eigenvalue
tolerances. It is not by itself an exact proof, since a true negative
eigenvalue smaller than `-1e-7` could hide below precision. To claim a rigorous
computer-assisted exclusion, either produce an exact rational/algebraic dual
certificate (e.g. exact LDL^T / rational Gram factorisation, or exact
`Fraction` KKT vectors where applicable) or certified interval/ball bounds for
the eigenvalues and residuals. The manifest's `synthetic`/status labels must
match this distinction (`numerical` vs `computer-assisted (exact arithmetic)`).

---

## 6. Failure taxonomy (reason codes)

`check_receipt.py` emits a structured verdict with:

```text
solver_not_clarabel, solver_status_not_optimal, solver_version_missing,
schema_invalid, scope_not_marked_synthetic, scope_missing_claim_scope,
problem_data_invalid,
primal_shape_mismatch, primal_not_symmetric, primal_not_psd,
primal_affine_residual_too_large,
dual_shape_mismatch, dual_not_symmetric, dual_not_psd,
dual_consistency_residual_too_large,
duality_gap_too_large,
reported_primal_objective_mismatch, reported_dual_objective_mismatch,
reported_min_eigenvalue_mismatch, reported_residual_mismatch,
claimed_bound_mismatch, hash_missing, hash_mismatch, manifest_unreadable
```

Acceptance requires **zero** failures. Multiple codes may appear for one
defect (e.g. a primal feasibility violation also increases the duality gap);
the fixture index lists the codes that must be present.

---

## 7. Exclusion / infeasibility receipts (alpha* <= 10-type claims)

The w20 fixture is an **optimal-value** receipt: a feasible primal/dual pair
with zero gap. A degree-4 NPA exclusion of `m = 11` messages is different: the
moment/localizer feasibility spectrahedron is claimed **empty**, so there is no
primal PSD point and the acceptance branch must be a separating/Farkas
certificate.

For such a claim the final verifier must require (in addition to solver
provenance and the same residual/PSD/report/hash checks):

1. the exact NPA moment/localizer block layout, monomial basis, clique
   localizers (`2x2` where applicable) and affine moment-consistency relations;
2. a dual separating certificate: multipliers for the affine equations and
   PSD dual blocks `Z_j >= 0` (one per primal block, min eigenvalues reported
   with the same `>= -1e-7` check);
3. a **strictly positive separating scalar** beyond an explicit margin (e.g.
   the dual objective gap `d* - p* > 0` in the phase-I SDP, or the Farkas
   scalar `c^T lambda > 0`), with the sign convention stated; near-zero does
   not exclude anything;
4. the dual consistency residual of the separating relation `<= 1e-6`;
5. an independent recomputation of that scalar and of every block eigenvalue;
6. a negative-control test showing that an `m = 10` feasible receipt is
   accepted and that an `m = 11` receipt missing the separating margin is
   rejected.

If instead the upper bound is produced as a fixed-parameter **dual-eigenvalue
pencil** `S(t) = S_0 + t S_1` (e.g. certificate threshold on the message
parameter), the receipt must store `t`, the affine pencil coefficients (or the
instantiated matrix at `t` plus the pencil definition), the minimum
eigenvalue at `t`, and the affine consistency residual. For all parameters in
the claimed range, PSD must hold (or the crossing point must be certified with
an interval/rational argument). The toy fixture's residual/PSD/gap booleans are
the same checks specialized to `t = 0` and an optimal-value pair.

**Not implemented by w20:** the infeasibility branch above has no passing or
failing synthetic fixture here; the lead/final verifier must add one before
relying on it for `alpha* <= 10`.

---

## 8. Assumptions of this fixture schema

- Real symmetric PSD blocks, trace inner product; single PSD variable per block.
- Primal is a maximization in equality form; dual multipliers are unconstrained
  (equalities) and the dual slack is `S_k = sum_i y_i A_{i,k} - C_k >= 0`.
- The w20 toy uses `diagonal` equality constraints only (`X_{block}[r,r] = rhs`,
  `r = col`); production receipts should carry full `A_i` blocks or a
  documented sparse encoding. `check_receipt.py` deliberately rejects
  unsupported constraint kinds rather than guessing.
- All matrices in the w20 fixtures are small and stored inline as nested JSON
  float64 lists. Production receipts with larger blocks should use
  `.npy/.npz` plus `shape`, `dtype`, and `sha256` in the manifest; the checker
  must load the referenced arrays and hash them before the same algebraic
  checks.
- The equations above are necessary and, for the toy optimal-value certificate,
  sufficient for the algebraic claim. They do not establish that the blocks
  encode a valid NPA level or that the bound decides `alpha*(C7^2)`.
- Synthetic fixtures are for verifier self-tests only; keep them outside any
  Pod-4 evidence list.
