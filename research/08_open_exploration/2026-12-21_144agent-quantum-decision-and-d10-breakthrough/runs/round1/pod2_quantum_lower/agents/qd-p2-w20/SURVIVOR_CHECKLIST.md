# Explicit checklist for any future m=11 survivor (`povm_code`, shared verifier v1.1.0)

Authority: `checks/verify_lower_and_quantum.py` (sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`).
Run everything CPU-only with
`CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## A. Mathematical witness (before packaging)

- [ ] Candidate is an actual m=11 zero-error ensemble: `rho` PSD trace 1,
      PSD effects/betas satisfying equal completeness and zero products on
      **all** confusable pairs; independent residual metric **< 1e-12**
      (prefer exact arithmetic / near-machine-precision exact construction).
- [ ] If numeric only, label "numerical survivor"; campaign requires exact
      algebraic/cyclotomic lift over Q(zeta7) before claiming `alpha*=11`.
- [ ] Independent recomputation of sum residual, cross Frobenius max, min
      eigenvalues, hermiticity using a separate script (e.g.
      `scripts/verify_ensemble_independent.py`).

## B. Manifest schema

- [ ] `"manifest_kind": "povm_code"` (or `"kind"`).
- [ ] Non-empty unique `"claim_id"` (unique among all objects in the verifier
      invocation; duplicates fail `global.unique_id`).
- [ ] `"claim_type": "povm_m11_code"` (only this with `m=11` can be accepted;
      `"povm_control"` is always `checked_noncertificate`, `accepted=false`).
- [ ] `"graph": "C7⊠²"` (accepted token set: `c7⊠c7`, `c7⊠²`, `c7⊠2`,
      `c7^2`, `c7×c7`, `c7xc7`, `c7strongc7`, `c7strongsquare`).
- [ ] `"m": 11` (JSON int; `claim.m_equals_11` enforced for
      `povm_m11_code`).
- [ ] `"rank": r` (JSON int ≥1) equals `rho.shape[0]` and equals numeric
      rank `count(eigvalsh(sym(rho)) > 1e-9)`.
- [ ] `"local_dimension"`: JSON int ≥ r (only this lower bound is checked;
      report honest local Hilbert dimension).
- [ ] `"sites"`: all 49 vertices `[[x,y],...]`, each ints 0..6, distinct;
      canonical order `[[x,y] for x in range(7) for y in range(7)]`
      (`u=x*7+y`). Effect axis `u` MUST correspond to `sites[u]`; if you
      reorder sites, permute effects identically. (Global automorphism
      relabeling preserves validity; a partial swap fails orthogonality.)

## C. Arrays in `.npz`

- [ ] `rho`: complex/float array shape `(r,r)`, finite; Hermitian
      `max|rho-rho^H| <= 1e-9`; PSD min eig `>= -1e-9`; trace error
      `|Tr(rho)-1| <= 1e-9`; numeric rank == r (beware eigenvalues ≤1e-9:
      a 36-dim rho with 33 eigenvalues >1e-9 fails schema — compress or
      construct full-rank).
- [ ] `effects` (or `betas` renamed or override `effects_key`): shape
      `(11,49,r,r)`, finite numeric; Hermitian max deviation `<= 1e-9`;
      every effect PSD min eig `>= -1e-9`.
- [ ] Optional `vectors` only if every effect is rank-one: shape
      `(11,49,r)`, numeric; `max|effects - v v^H| <= 1e-12`.
      Omit the `vectors` key entirely for rank>1 effects.
- [ ] Completeness: `max_i ||sum_u effects[i,u] - rho||_F <= 1e-9`.
- [ ] Orthogonality: `max_{i<j, u,v confusable incl. u=v} ||effects[i,u] @
      effects[j,v]||_F` **strictly `< 1e-12`** over 441 ordered confusable
      pairs per message pair. (Not `<=`; trace alone is not the test.)
- [ ] No NaN/Inf; dtype kind f/i/u/c; `.npz` loadable with
      `allow_pickle=False`.

## D. Data provenance and packaging

- [ ] Save arrays with `scripts/manifest_builder.py:save_povm_arrays` or
      equivalent; record shape/dtype/bytes receipts.
- [ ] Set `data.path` relative to the manifest directory (or absolute) and
      `data.sha256` = actual `.npz` file SHA-256.
- [ ] `data.rho_key`/`effects_key`/`vectors_key` match stored keys
      (defaults `rho`/`effects`/`vectors`).
- [ ] Do not modify any prior/other agent arrays; write only under your own
      agent directory.

## E. Shared-verifier acceptance

- [ ] Run verifier on the manifest in a fresh CPU-only subprocess; expect
      exit code **0**.
- [ ] Inspect `results[0]`: `ok == true`, `accepted == true`,
      `status == "verified_m11_code"`, `details.claim_type ==
      "povm_m11_code"`, `details.m == 11`, `details.orthogonality... <
      1e-12`, `summary.accepted_as_certificate == 1`.
- [ ] Confirm all checks pass (not just orthogonality); save full JSON
      report, stderr (empty) and exit code.
- [ ] If any check fails: label `status="rejected"`; do **not** describe as
      a code or certificate. Near-candidates must remain
      `povm_control`/diagnostic or be withheld from certificate manifests.

## F. Exactness and reporting

- [ ] Produce exact algebraic/cyclotomic Q(zeta7) certificate for the
      m=11 POVM before any claim resolving `alpha*(C7⊠²)`; float64
      `verified_m11_code` is numerical acceptance only.
- [ ] Record verifier sha256, Python/numpy versions, array/manifest hashes,
      full logs; update submission honestly with `best_residual`, status and
      limitations.
- [ ] Re-run independent residual audit; compare to reported values to
      `<= 1e-12` absolute.
