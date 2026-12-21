# Exact certificate formats

The copied `checks/verify_lower_and_quantum.py` is the first-line verifier
(`--schema` prints its complete machine-readable interface). It accepts:

- `kind: "discrete_z7"` witness JSONs with explicit integer `points` in
  `[0,6]^d` and `claimed_M = len(points)` — verified by independent big-int
  bitmask and direct cyclic-coordinate methods;
- `kind: "continuous_torus"` witness JSONs with exact rational string
  coordinates — exact Fraction cyclic L∞≥1 modulo 7/2;
- `manifest_kind: "npa_degree4"` quantum-upper manifests requiring level 4,
  `claim_type: "upper"`, CLARABEL, bounded primal-dual agreement, PSD
  eigenvalue receipts, and a dual objective gap ≥ 1e-6;
- `manifest_kind: "povm_code"` with `claim_type: "povm_m11_code"` (or
  `povm_control`), graph C7⊠², m=11, explicit site list, rank, local dimension,
  and arrays; exact Gram/orthogonality/PSD/completeness checks;
- `manifest_kind: "lean_module"` with file hashes, Lean 4.32.2 compile exit 0,
  `#print axioms` output and allowed axiom set.

See the verifier `--schema` for required fields before producing a manifest.

## Rational Farkas certificate for m=11 infeasibility

Pod 1's preferred proof is a **rational PSD / Farkas dual certificate**. Pod 6
owns a new `checks/verify_rational_farkas.py` (with selftests) and will document
its manifest fields there. Required semantics:

- exact rational (integer numerator / positive denominator) matrices or
  polynomials representing the symmetry-reduced SDP, plus the dual vector/matrix
  `Y ≽ 0` (or exact rational PSD factorization);
- an exact algebraic identity/certificate proving the Farkas infeasibility
  inequality, not a float64 eigenvalue or SCS residual;
- explicit reconstruction map from symmetry-reduced variables back to the full
  degree-4 moment/localizer system, with hashes of the equation and block data;
- a standalone Python script that recomputes the exact certificate and reports
  success/failure deterministically.

A `CLARABEL` high-precision primal-dual solve may locate the certificate; only
the rationalized/interval-checked exact object is a proof.

## POVM m=11 code

Use the existing `povm_code` schema from `--schema`. Save matrices in `.npz`
with shape/dtype arrays, provide file SHA-256s, a site list of 11 vertices in
C7⊠², rank/local dimension metadata, and Gram/orthogonality/completeness
residuals. Threshold is `<1e-12` for a numerical survivor; a claim of resolving
alpha* must additionally provide an exact algebraic/cyclotomic lift over Q(zeta7).

## Lean

Each delivered `.lean` module must be compiled with `/opt/homebrew/bin/lean`
(4.32.2), use only `Init` (optionally `Init.Omega` if already allowed by prior
policy), have no `#eval`, no `native_decide`, no `sorry`/`admit`/custom axiom,
and carry a complete `#print axioms` log whose axiom set is a subset of
`{propext, Classical.choice, Quot.sound}`. Package a `lean_module` manifest
matching the verifier schema.
