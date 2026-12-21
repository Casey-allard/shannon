# Exact witness formats

All witness files are UTF-8 JSON. Use unique ids, include source/provenance, and
never put floating-point coordinates in a rational torus witness.

## 1. Discrete `Z_7^d` independent set

```json
{
  "witness_id": "pod1-d5-M368-v1",
  "kind": "discrete_z7",
  "d": 5,
  "claimed_M": 368,
  "points": [[0, 0, 0, 0, 0], [1, 2, 3, 4, 5]],
  "source": {
    "pod": "pod1_lower_records",
    "agent": "agent-name",
    "method": "Lovasz-field variance + LNS"
  },
  "notes": "Optional description; M is len(points)."
}
```

Requirements:

- `d` integer 1..16; `points` list of `claimed_M` distinct integer vectors in
  `[0,6]^d`.
- Zero-conflict: for every two points there is a coordinate whose cyclic
  distance mod 7 is at least 2 (equivalently no pair has all-coordinate cyclic
  distance <=1).
- Verifier independently checks using (i) exact big-integer bitmasks and
  (ii) a separate direct cyclic-coordinate/Chebyshev conflict test.

## 2. Exact rational continuous-torus packing

Coordinates live in the cyclic torus `R / (7/2) Z`; a point is a list of
rational coordinates in `[0,7/2)`. Strings `"p"` or `"p/q"` are parsed with
`fractions.Fraction` (integers are also accepted).

```json
{
  "witness_id": "pod2-torus-d5-M369-v1",
  "kind": "continuous_torus",
  "d": 5,
  "claimed_M": 369,
  "points": [
    ["0", "1/7", "2/7", "3/7", "4/7"],
    ["1/2", "9/14", "0", "1/3", "5/7"]
  ],
  "source": {
    "pod": "pod2_torus_highd",
    "agent": "agent-name",
    "method": "lattice + FIRE + exact fraction snapping"
  },
  "notes": "Exact rational centers; cyclic L_infinity minimum must be >= 1."
}
```

Requirements:

- `points` has exactly `claimed_M` distinct rational vectors of length `d`.
- Each coordinate satisfies `0 <= x < 7/2`.
- For every pair, `max_i min(|x_i-y_i|, 7/2-|x_i-y_i|) >= 1` exactly.
- Verifier must use `Fraction` only for the certification (numpy/float may be
  used for discovery, never as the final record evidence).
- The certificate part of `checks/verify_lower_and_quantum.py` should state the
  exact inequality `Fraction(M) > Fraction("3.2588407547461085") ** d` for a
  claimed bound improvement.

## 3. Quantum upper / lower evidence (Pod 4)

Pod 4 upper/lower files live under
`runs/round1/pod4_quantum_alpha/upper/` and `.../lower/`. Each claim directory
must contain a machine-readable `manifest.json` plus runnable scripts and
captured outputs. The manifest must state:

- exact definition of the NPA level/moment basis/localizers and the claim;
- solver, status, primal and dual objective, residuals, and PSD minimum
  eigenvalues (CLARABEL required; SCS-only is not accepted);
- for a proposed `alpha* = 10` upper certificate, an explicit exact or
  verified dual-eigenvalue receipt with margins;
- for a proposed `m=11` POVM code, explicit site list, effects/matrices,
  rank, local dimension, Gram/orthogonality residual (<1e-12), and a separate
  verifier; store large arrays in `.npy/.npz` with shape/dtype hashes.

`checks/verify_lower_and_quantum.py` is the final authority and defines its
exact CLI in `checks/README.md`; Pod 6 owns that interface and must provide
self-tests for every accepted format.
