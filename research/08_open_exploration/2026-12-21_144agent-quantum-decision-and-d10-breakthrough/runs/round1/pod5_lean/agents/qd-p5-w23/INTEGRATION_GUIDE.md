# Pod-1 rational Farkas certificate -> Lean obligation integration guide

Agent `qd-p5-w23`, Pod 5 (Lean 4.32.2), Round 1.

This is the machine-readable mapping requested by the assignment: how the
exact rational PSD / Cholesky / Farkas data produced by Pod 1 (and re-checked
by Pod 6's rational verifier) maps onto the Lean schema kernel-checked in
[qd-p5-w23.lean](qd-p5-w23.lean).  The canonical JSON mapping is embedded at
the end of this file and is also available verbatim as
[INTEGRATION_GUIDE.json](INTEGRATION_GUIDE.json).

## 1. Contract in one paragraph

Pod 1's preferred upper-bound proof is an exact rational PSD / Farkas dual
certificate for the symmetry-reduced degree-4 SDP (see
`CERTIFICATE_FORMAT.md`).  Pod 1 should export: (a) each rational PSD block
`Y` of the dual/moment system together with an exact rational factorization
`Y = L D L^T` (`D >= 0`) or `Y = G G^T`; (b) the exact rational linear (or
SDP) Farkas multipliers `y` and affine data `(A, b)`; (c) the reconstruction
map and hashes as metadata.  The scheme here is the canonical contract
`pod5-rational-cert/1.0`; the exporter also accepts the documented Pod-1
aliases (`matrix`, `A_ub`, `b_ub`, `multiplier`, `sdp`, `constraints`,
`dual`, ...).  The reference checker [rational_verifier_ref.py](rational_verifier_ref.py)
re-verifies everything with `fractions.Fraction` only, and
[export_lean_check.py](export_lean_check.py) emits a standalone Lean file in
which every obligation is a `by decide` theorem over exact integer pairs.

## 2. Rational encoding (no floats)

| Layer | Encoding |
| --- | --- |
| JSON (Pod 1 / Pod 6) | integers, or strings `"p"` / `"p/q"` with `q > 0`; JSON floats, booleans, NaN/Infinity rejected |
| Reference checker | `fractions.Fraction` and `int` only; deterministic PASS/FAIL JSON |
| Lean schema | `abbrev Q := Int × Nat`; `qEq x y := x.1 * y.2 == y.1 * x.2`; `qWF` requires denominator `> 0`; matrices are `List (List Q)` |

## 3. Pod-1 field vocabulary and obligation mapping

The full machine-readable table is in the JSON block below.  Compact view:

| Pod-1 semantic data | Canonical certificate field | Lean data | Lean obligation (`by decide`) |
| --- | --- | --- | --- |
| rational PSD dual/moment block `Y >= 0` | `psd_blocks[i].A` (+ `ldl = {L, D}` or `cholesky = {G}`) | `exp_<id>_A`, `exp_<id>_L`, `exp_<id>_D` (or `_G`) | `ldlValid n A L D = true` or `choleskyValid n A G = true` |
| exact PSD factorization | `ldl.L`, `ldl.D` / `cholesky.G` | `exp_<id>_L`, `exp_<id>_D` / `exp_<id>_G` | same as above |
| rational linear Farkas dual | `farkas = {A, b, y}` (aliases `A_ub`, `b_ub`, `multiplier`) | `expFarkas_A`, `expFarkas_b`, `expFarkas_y` | `farkasValid m n A b y = true` |
| exact SDP infeasibility witness | `sdp_infeasibility = {equations, y, S, S_ldl}` | `expSdp_As`, `expSdp_b`, `expSdp_y`, `expSdp_S`, `expSdp_SL`, `expSdp_SD` | `sdpInfeasibleValid n As b y S SL SD = true` |
| reconstruction map + hashes | metadata (`reconstruction`), not a certificate section | none | metadata only, not kernel-exported this round |
| CLARABEL / source provenance | metadata | none | metadata only; never a proof |

### Soundness of each obligation

* `ldlValid n A L D`: `L` is unit lower triangular, `D` is diagonal with
  `D_i >= 0`, and `A = L D L^T` exactly.  Then for every rational `x`,
  `x^T A x = sum_i D_i * (L^T x)_i^2 >= 0`.  The Lean file additionally proves
  the concrete semantic quadratic-form nonnegativity `exARat_psd` over `Rat`.
* `choleskyValid n A G`: `A = G G^T` exactly, so
  `x^T A x = (G^T x)^T (G^T x) >= 0`.
* `farkasValid m n A b y`: `y >= 0`, `y^T A = 0`, `y^T b < 0`; if `A x <= b`
  then `0 = (y^T A) x <= y^T b < 0`, contradiction.
* `sdpInfeasibleValid n As b y S SL SD`: `S = sum_i y_i A_i` exactly,
  `S >= 0` via the LDL certificate `(SL, SD)`, and `y^T b < 0`; if
  `<A_i, X> = b_i` with `X >= 0`, then
  `0 <= <S, X> = sum_i y_i <A_i, X> = y^T b < 0`, contradiction.

## 4. What is actually kernel-checked in this round

* [qd-p5-w23.lean](qd-p5-w23.lean) — `import Init` only; 16 main theorems,
  every one with `#print axioms`; axiom union is exactly
  `{propext, Classical.choice, Quot.sound}`; strict v1.1.0 manifest accepted
  by `checks/verify_lower_and_quantum.py --rerun-lean` (`ok: true`).
* Concrete 3x3 rational PSD fixture `exA = [[4,2,2],[2,5,-1],[2,-1,4]]`
  with exact `A = L diag(4,4,2) L^T` and positive-definite check, plus
  tampered-factor negative checks.
* Concrete 3x3 rational Cholesky fixture `exA2 = G G^T`.
* Concrete rational linear Farkas certificate:
  `A = [[1,0,1/2],[0,1,-1/2],[-1,-2,1/2]]`, `b = [3/2,1,-5]`,
  `y = [1,2,1]` (`y^T A = 0`, `y^T b = -3/2 < 0`), with `farkasValid` proved
  by `decide` and semantic infeasibility `exFarkas_infeasible` over `Rat`,
  plus tampered multiplier rejected.
* Concrete 2x2 rational SDP infeasibility fixture:
  `A1 = [[1,1],[1,1]]`, `A2 = [[1,-1],[-1,1]]`, `b = [1,-1]`, `y = [1,2]`,
  `S = A1 + 2 A2 = [[3,-1],[-1,3]] = SL diag(3,8/3) SL^T`, `y^T b = -1 < 0`.
* [export_demo/ExportedCheck.lean](export_demo/ExportedCheck.lean) — generated
  from [example_certificate.json](example_certificate.json) by the exporter,
  compiled exit 0, strict manifest accepted.
* [export_demo_pod1/ExportedCheck.lean](export_demo_pod1/ExportedCheck.lean) —
  generated from the Pod-1 alias payload [pod1_style_example.json](pod1_style_example.json),
  compiled exit 0, strict manifest accepted.
* [rational_verifier_ref.py](rational_verifier_ref.py) — deterministic
  selftests 20/20 (positive and negative fixtures listed in
  [selftest_output.txt](selftest_output.txt)); canonical example report
  `OVERALL PASS` in [example_check_output.txt](example_check_output.txt).

## 5. Honest scope / open obligations for the full Pod-1 certificate

The Lean obligations in this package are concrete `by decide` checks on
small explicit rational matrices (tested 2x2 and 3x3).  Pod 1's full
degree-4 symmetry-reduced SDP has thousands of variables; direct kernel
reduction of a single `decide` term over a matrix of that dimension is not
the Round-1 deliverable and is not claimed.  The scale path is:

1. keep the exact rational encoding and canonical schema unchanged;
2. generalize the `ldlValid` / `choleskyValid` / `farkasValid` /
   `sdpInfeasibleValid` list-based definitions to a generic Lean checker with
   a once-proven soundness theorem (or a reflected certificate checker);
3. pin the Pod-1 reconstruction map and all input hashes separately; those
   remain metadata-only in `pod5-rational-cert/1.0`.

No full Pod-1 SDP dual, reconstruction map, or solver transcript is
kernel-certified here.  The reference checker is the exact-arithmetic
front end; the Lean module is the kernel-checked demonstration core.

## 6. Reproduce

Run from this directory with the pinned Python and `CUDA_VISIBLE_DEVICES=""`:

```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_verifier_ref.py --selftest
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_verifier_ref.py --check example_certificate.json --json-out example_report.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  export_lean_check.py --in pod1_style_example.json --out-dir export_demo_pod1 \
  --namespace Pod5ExportPod1 --compile
```

Strict Lean manifest verification is run from the campaign root:

```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w23/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round1/pod5_lean/agents/qd-p5-w23/verifier_result.json
```

## 7. Machine-readable mapping

```json
{
  "agent": "qd-p5-w23",
  "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
  "canonical_certificate_schema": "pod5-rational-cert/1.0",
  "certificate_sections": {
    "farkas": {
      "accepted_keys": [
        "A",
        "A_ub",
        "A_ineq",
        "b",
        "b_ub",
        "rhs",
        "y",
        "dual",
        "multiplier"
      ],
      "purpose": "linear infeasibility certificate A x <= b: y >= 0, y^T A = 0, y^T b < 0"
    },
    "psd_blocks": {
      "accepted_keys": [
        "A",
        "matrix",
        "ldl",
        "L",
        "D",
        "cholesky",
        "G",
        "id",
        "block_id"
      ],
      "purpose": "PSD blocks of the rational dual / moment matrix (Y >= 0 blocks)"
    },
    "sdp_infeasibility": {
      "accepted_keys": [
        "equations",
        "constraints",
        "y",
        "dual",
        "multiplier",
        "S",
        "S_ldl",
        "ldl"
      ],
      "purpose": "SDP infeasibility certificate <A_i,X> = b_i, X >= 0: S = sum_i y_i A_i >= 0 and y^T b < 0"
    }
  },
  "dimension_and_scale": {
    "direct_decide_scope": "small certificate cores (tested 2x2 and 3x3 blocks)",
    "not_claimed": "No full Pod-1 4,957-variable SDP dual or reconstruction map is kernel-certified by this package; only the end-to-end schema, reference checker, exporter, and small concrete kernel-checked fixtures are delivered.",
    "pod1_full_scale": "the full degree-4 symmetry-reduced SDP has thousands of variables; direct kernel reduction of a single by decide term is not a scalable path for the full matrix",
    "scale_path": [
      "export the exact rational data unchanged into the same Q/List schema",
      "replace the concrete by decide certificate check with a generic Lean checker plus a once-proven soundness theorem",
      "pin the reconstruction map and all input hashes as a separate metadata obligation"
    ],
    "tested_kernel_dimensions": {
      "farkas": {
        "m": 3,
        "n": 3
      },
      "psd_blocks": [
        3
      ],
      "sdp_S": [
        2
      ]
    }
  },
  "field_mapping": [
    {
      "lean_data": [
        "exp_<id>_A : List (List Q)",
        "exp_<id>_L : List (List Q)",
        "exp_<id>_D : List (List Q) (diagonal)"
      ],
      "lean_declaration_pattern": "Pod5Export.<id>_ldl_valid",
      "lean_obligation": "ldlValid n exp_<id>_A exp_<id>_L exp_<id>_D = true",
      "lean_proof": "by decide",
      "obligation_id": "psd.<block>.ldl",
      "pod1_field_aliases": [
        "psd_blocks[i].A",
        "psd_blocks[i].matrix",
        "psd[i].A",
        "blocks[i].A",
        "psd_blocks[i].L",
        "psd_blocks[i].D"
      ],
      "pod1_semantic_field": "symmetry-reduced rational PSD block / dual matrix Y with an exact rational LDL^T factorization",
      "reference_check": "A symmetric; L unit lower triangular; D_i >= 0; exact entrywise identity A = L diag(D) L^T over Fraction",
      "reference_field": "psd_blocks[i].A plus psd_blocks[i].ldl = {L: matrix, D: vector-or-diagonal-matrix}",
      "soundness": "A = L D L^T with L unit lower triangular and D >= 0 gives x^T A x = sum_i D_i (L^T x)_i^2 >= 0, hence A is PSD"
    },
    {
      "lean_data": [
        "exp_<id>_A : List (List Q)",
        "exp_<id>_G : List (List Q)"
      ],
      "lean_declaration_pattern": "Pod5Export.<id>_cholesky_valid",
      "lean_obligation": "choleskyValid n exp_<id>_A exp_<id>_G = true",
      "lean_proof": "by decide",
      "obligation_id": "psd.<block>.cholesky",
      "pod1_field_aliases": [
        "psd_blocks[i].cholesky.G",
        "psd_blocks[i].G"
      ],
      "pod1_semantic_field": "exact rational Cholesky / square-root factor G for a PSD block",
      "reference_check": "A symmetric; exact entrywise identity A = G G^T over Fraction",
      "reference_field": "psd_blocks[i].A plus psd_blocks[i].cholesky = {G: matrix}",
      "soundness": "A = G G^T gives x^T A x = (G^T x)^T (G^T x) >= 0, hence A is PSD"
    },
    {
      "lean_data": [
        "exp_<id>_A",
        "synthesized exp_<id>_L and exp_<id>_D when the computed permutation is identity"
      ],
      "lean_declaration_pattern": "Pod5Export.<id>_ldl_valid",
      "lean_obligation": "ldlValid n exp_<id>_A exp_<id>_L exp_<id>_D = true when permutation = identity; otherwise obligation deferred",
      "lean_proof": "by decide",
      "obligation_id": "psd.<block>.computed",
      "pod1_field_aliases": [
        "psd_blocks[i].A",
        "psd_blocks[i].matrix"
      ],
      "pod1_semantic_field": "PSD block with no explicit factorization supplied",
      "reference_check": "exact Fraction symmetric-pivoted LDL^T algorithm accepts PSD, rejects negative pivot / zero diagonal with nonzero residual block",
      "reference_field": "psd_blocks[i].A only",
      "soundness": "same LDL^T soundness; non-identity symmetric permutation is not yet supported by a Lean permutation-soundness lemma"
    },
    {
      "lean_data": [
        "expFarkas_A : List (List Q)",
        "expFarkas_b : List Q",
        "expFarkas_y : List Q"
      ],
      "lean_declaration": "Pod5Export.expFarkas_valid",
      "lean_obligation": "farkasValid m n expFarkas_A expFarkas_b expFarkas_y = true",
      "lean_proof": "by decide",
      "obligation_id": "farkas.linear_infeasibility",
      "pod1_field_aliases": [
        "farkas.A",
        "farkas.A_ub",
        "farkas.A_ineq",
        "farkas.b",
        "farkas.b_ub",
        "farkas.rhs",
        "farkas.y",
        "farkas.dual",
        "farkas.multiplier",
        "farkas_dual"
      ],
      "pod1_semantic_field": "rational linear Farkas dual: y >= 0, y^T A = 0, y^T b = -gap < 0 proves A x <= b infeasible",
      "reference_check": "y_i >= 0; every entry of y^T A is exactly 0; y^T b < 0",
      "reference_field": "farkas = {A: m x n, b: [m], y: [m]}",
      "soundness": "for any x with A x <= b, 0 = y^T A x <= y^T b < 0 is a contradiction"
    },
    {
      "lean_data": [
        "expSdp_A<i>",
        "expSdp_As : List (List (List Q))",
        "expSdp_b",
        "expSdp_y",
        "expSdp_S",
        "expSdp_SL",
        "expSdp_SD"
      ],
      "lean_declaration": "Pod5Export.expSdp_infeasible_valid",
      "lean_obligation": "sdpInfeasibleValid n expSdp_As expSdp_b expSdp_y expSdp_S expSdp_SL expSdp_SD = true",
      "lean_proof": "by decide",
      "obligation_id": "sdp_infeasibility.farkas",
      "pod1_field_aliases": [
        "sdp_infeasibility.equations",
        "sdp.constraints",
        "sdp_infeasibility.y",
        "sdp.dual",
        "sdp_infeasibility.S",
        "sdp_infeasibility.S_ldl",
        "sdp.ldl"
      ],
      "pod1_semantic_field": "exact rational SDP infeasibility witness: equations <A_i,X> = b_i, X >= 0, multiplier y, S = sum_i y_i A_i >= 0, y^T b < 0",
      "reference_check": "S equals sum_i y_i A_i exactly; S symmetric PSD by exact LDL^T or supplied S_ldl; y^T b < 0",
      "reference_field": "sdp_infeasibility = {equations: [{A: n x n, b}], y: [...], S?: n x n, S_ldl?: {L, D}}",
      "soundness": "for any X >= 0 with <A_i,X> = b_i: 0 <= <S,X> = sum_i y_i <A_i,X> = y^T b < 0, a contradiction"
    },
    {
      "lean_data": [],
      "lean_declaration": null,
      "lean_obligation": "NOT exported in this round",
      "lean_proof": null,
      "obligation_id": "reconstruction.map_and_hashes",
      "pod1_field_aliases": [
        "reconstruction.map",
        "reconstruction.hashes",
        "reconstruction"
      ],
      "pod1_semantic_field": "explicit reconstruction map from symmetry-reduced variables back to the full degree-4 moment/localizer system, with hashes of equation and block data",
      "reference_check": "metadata only: the reference checker does not validate reconstruction maps",
      "reference_field": "not part of pod5-rational-cert/1.0 verification sections; carried as metadata",
      "soundness": "must be checked by Pod-1/Pod-6 reconstruction code and SHA-256 pinning; open obligation for the full Pod-1 certificate",
      "status": "metadata_only"
    },
    {
      "lean_data": [],
      "lean_declaration": null,
      "lean_obligation": "NOT exported",
      "lean_proof": null,
      "obligation_id": "provenance.solver_and_hashes",
      "pod1_field_aliases": [
        "solver",
        "provenance",
        "source",
        "hashes"
      ],
      "pod1_semantic_field": "CLARABEL locate-only provenance, source file hashes, certificate hashes",
      "reference_check": "not a mathematical certificate; solver output alone never accepted",
      "reference_field": "metadata only",
      "soundness": "CLARABEL only locates the rational candidate; the exact Fraction reference checker and the Lean kernel check are the proof",
      "status": "metadata_only"
    }
  ],
  "files": {
    "canonical_example": "example_certificate.json",
    "exported_lean_demo": "export_demo/ExportedCheck.lean",
    "exported_lean_pod1_demo": "export_demo_pod1/ExportedCheck.lean",
    "exporter": "export_lean_check.py",
    "lean_manifest": "lean_manifest.json",
    "lean_primary": "qd-p5-w23.lean",
    "pod1_alias_example": "pod1_style_example.json",
    "reference_checker": "rational_verifier_ref.py"
  },
  "guide_schema": "pod5-rational-integration/1.0",
  "lean_schema": "pod5-lean-rational-cert/1.0",
  "rational_encoding": {
    "json": "integer or string 'p' or 'p/q' with q > 0; JSON floats, bools, NaN and Infinity are rejected",
    "lean": "Q := Int x Nat; qEq cross-multiplies; qWF requires denominator > 0; matrices are List (List Q)",
    "lean_arithmetic": "exact integer pair arithmetic; kernel reduction via ordinary def and by decide",
    "reference_arithmetic": "fractions.Fraction only (no float anywhere)"
  }
}
```
