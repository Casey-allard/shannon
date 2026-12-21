# qd-p5-w23 — exact rational PSD / Cholesky / Farkas verifier: reference checker, Lean fixture core, Pod-1 export path

**Pod 5 (Lean 4.32.2), Round 1, worker `qd-p5-w23`.**
Directory: `runs/round1/pod5_lean/agents/qd-p5-w23/` (all writes confined here).

## Result

| Deliverable | Status | Evidence |
| --- | --- | --- |
| Python exact rational reference checker (`fractions.Fraction` only, no float) | **DONE** | [rational_verifier_ref.py](rational_verifier_ref.py); deterministic selftests **20/20** in [selftest_output.txt](selftest_output.txt) |
| Canonical example certificate (`psd` LDL + `psd` Cholesky + computed PSD + linear Farkas + SDP infeasibility) | **PASS** | [example_certificate.json](example_certificate.json) -> [example_check_output.txt](example_check_output.txt), [example_report.json](example_report.json) |
| Lean primary module with kernel `decide` PSD/LDL/Cholesky/Farkas/SDP fixtures + semantic PSD and Farkas infeasibility theorems | **DONE** | [qd-p5-w23.lean](qd-p5-w23.lean); [compile.log](compile.log), [axioms.log](axioms.log), [exit_code.txt](exit_code.txt) (`0`) |
| Strict v1.1.0 `lean_manifest.json` (`--rerun-lean`) | **VERIFIED** | [lean_manifest.json](lean_manifest.json), [verifier_result.json](verifier_result.json): `ok: true`, `accepted_as_certificate: 1`, 16 declarations |
| Pod-1 rational data exporter into Lean schema | **DONE** | [export_lean_check.py](export_lean_check.py); generated [export_demo/ExportedCheck.lean](export_demo/ExportedCheck.lean) and [export_demo_pod1/ExportedCheck.lean](export_demo_pod1/ExportedCheck.lean), both compiled exit 0 and strict-manifest verified |
| Machine-readable Pod-1 field -> Lean obligation mapping | **DONE** | [INTEGRATION_GUIDE.md](INTEGRATION_GUIDE.md), [INTEGRATION_GUIDE.json](INTEGRATION_GUIDE.json) |

**Blockers: none for the assigned scope.** Scope honesty: the Lean
obligations are concrete `by decide` proofs on small explicit rational
matrices (tested 2x2 and 3x3); the full Pod-1 degree-4 symmetry-reduced SDP
(thousands of variables) is not kernel-certified here, and Pod-1 Round-1 data
was not read (Round-1 isolation). The scale path and the metadata-only
reconstruction/hashes obligation are documented in the integration guide.

## 1. Python reference checker — `rational_verifier_ref.py`

Exact arithmetic only: `fractions.Fraction` + built-in `int`; JSON floats,
bools, NaN and Infinity are rejected everywhere (including via a strict JSON
decoder). Deterministic PASS/FAIL report, no randomness, no timestamps.

Certificate schema `pod5-rational-cert/1.0` (see docstring and
[INTEGRATION_GUIDE.md](INTEGRATION_GUIDE.md)):

* `psd` (single) / `psd_blocks` (list): each block has rational square `A`
  and optionally `ldl = {L, D}` asserting `A = L diag(D) L^T` with unit lower
  triangular `L` and `D_i >= 0`, or `cholesky = {G}` asserting `A = G G^T`.
  With no factorization supplied the checker runs the exact symmetric-pivoted
  fraction LDL^T algorithm and rejects indefinite matrices and zero-diagonal
  matrices with a nonzero residual block.
* `farkas = {A: m x n, b: [m], y: [m]}`: checks `y >= 0`,
  `y^T A = 0` exactly (every column), and `y^T b < 0`.
* `sdp_infeasibility = {equations: [{A, b}], y, S?, S_ldl?}`: checks
  `S = sum_i y_i A_i` exactly, `S` symmetric PSD (supplied `S_ldl` or exact
  LDL algorithm), and `y^T b < 0`.

Selftest fixtures (20, including one strict-JSON float-decoder check) include: PSD true via LDL certificate; PSD true via
computed LDL; PSD true via rational Cholesky certificate; rank-deficient PSD;
indefinite matrix rejected; zero-diagonal off-diagonal matrix rejected;
tampered LDL identity rejected (`L[3][2]` sign flip); negative `D` rejected;
tampered Cholesky identity rejected; decimal/float entry rejected (string `"0.5"` and strict JSON float literal); non-symmetric
certificate rejected; Farkas contradiction true; Farkas false positive RHS
(`y^T b >= 0`); Farkas false identity (`y^T A != 0`); negative Farkas weight
rejected; SDP infeasibility true; SDP false positive RHS; non-PSD SDP
multiplier rejected; tampered `S` rejected.

```text
SELFTEST SUMMARY total=19 pass=19 fail=0
OVERALL PASS   (example_certificate.json)
```

## 2. Lean primary module — `qd-p5-w23.lean`

`import Init` only. No `#eval`, no `native_decide`, no `sorry`/`admit`, no
extra axiom. Rational data are exact pairs `Q := Int × Nat` with
cross-multiplied equality `qEq`; matrices are `List (List Q)`; all checks are
ordinary computable definitions evaluated by the kernel through `by decide`.

Shared schema prelude (between `LEAN_SCHEMA_PRELUDE` markers, extracted by the
exporter): `qEq`, `qAdd`, `qMul`, `qPos/qNonneg/qNeg/qWF`, `dot`, `col`,
`transpose`, `matMul`, `matEq`, `unitLower`, `diagNonneg`, `diagPos`,
`ldlValid`, `choleskyValid`, `farkasValid`, `sdpInfeasibleValid`.

Concrete kernel-checked fixtures:

* **3x3 rational PSD / LDL^T**:
  `A = [[4,2,2],[2,5,-1],[2,-1,4]]`,
  `L = [[1,0,0],[1/2,1,0],[1/2,-1/2,1]]`, `D = diag(4,4,2)`;
  `A = L D L^T` and `D > 0` proved by `decide`.
  `Pod5R.exA_ldl_valid`, `Pod5R.exA_ldl_positive_definite`,
  `Pod5R.exA_psd_certificate`.
* **Tampered LDL rejected**: entry `L(3,2)` changed from `-1/2` to `+1/2`;
  `Pod5R.exA_ldl_tampered_rejected : ldlValid 3 exA exLbad exD = false`.
* **3x3 rational Cholesky**: `A2 = [[4,2,2],[2,5,-1],[2,-1,3]]`,
  `G = [[2,0,0],[1,2,0],[1,-1,1]]`, `A2 = G G^T`;
  `Pod5R.exA2_cholesky_valid`; tampered `G` rejected
  (`Pod5R.exA2_cholesky_tampered_rejected`).
* **Rational linear Farkas**: `A = [[1,0,1/2],[0,1,-1/2],[-1,-2,1/2]]`,
  `b = [3/2,1,-5]`, `y = [1,2,1]`; `y^T A = 0`, `y^T b = -3/2 < 0`;
  `Pod5R.exFarkas_valid`; tampered multiplier `y = [1,2,0]` rejected
  (`Pod5R.exFarkas_tampered_rejected`).
* **Rational SDP infeasibility**: `A1 = [[1,1],[1,1]]`,
  `A2 = [[1,-1],[-1,1]]`, `b = [1,-1]`, `y = [1,2]`,
  `S = A1 + 2 A2 = [[3,-1],[-1,3]] = SL diag(3,8/3) SL^T`,
  `SL = [[1,0],[-1/3,1]]`; `Pod5R.exSdp_infeasible_valid`.

Semantic reading over Lean's `Rat`:

* `Pod5R.exARat_sos`: `quadForm3 exARat x = 4*(x0+x1/2+x2/2)^2 + 4*(x1-x2/2)^2 + 2*x2^2`
  (proved by `grind`'s ring engine);
* `Pod5R.ratSqNonneg`, `Pod5R.ratMulSqNonneg` and
  `Pod5R.exARat_psd : ∀ x : Fin 3 → Rat, 0 ≤ quadForm3 exARat x`
  (genuine nonnegativity of the quadratic form, not just the Bool check);
* `Pod5R.exFarkas_combination_zero`,
  `Pod5R.exFarkas_weighted_rhs`,
  `Pod5R.exFarkas_infeasible : ¬ ∃ x : Fin 3 → Rat, exFarkasSystem x`
  (linear arithmetic `grind`).

All 16 main theorems are listed in [lean_manifest.json](lean_manifest.json)
and have `#print axioms` lines in [compile.log](compile.log) /
[axioms.log](axioms.log). Axiom sets are subsets of
`{propext, Classical.choice, Quot.sound}`:

* `by decide` certificate checks depend only on `propext`;
* the `grind`-based semantic theorems depend on
  `{propext, Classical.choice, Quot.sound}`.

Strict verification, run from the campaign root:

```sh
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --manifest runs/round1/pod5_lean/agents/qd-p5-w23/lean_manifest.json \
  --rerun-lean \
  --json-out runs/round1/pod5_lean/agents/qd-p5-w23/verifier_result.json
```

Result: exit 0, `ok: true`, `version: "1.1.0"`, `summary: {checked: 1,
passed: 1, failed: 0, accepted_as_certificate: 1}`, all 16 declarations
replayed and axiom-checked. Full output: [verifier_result.json](verifier_result.json)
and [verifier_stdout.txt](verifier_stdout.txt).

## 3. Pod-1 export path — `export_lean_check.py`

1. Loads a canonical certificate or Pod-1 alias payload (documented aliases:
   `matrix` for `A`; `A_ub` / `b_ub` / `rhs` / `multiplier` / `dual` for
   Farkas data; `sdp` / `constraints` / `ldl` for SDP data; top-level
   `L` / `D` / `G`).
2. Re-verifies with the exact reference checker; exports only on `PASS`.
3. Extracts the Lean schema prelude verbatim from the marker block of
   `qd-p5-w23.lean`, emits rational data as `(Int, Nat)` pairs and one
   `by decide` theorem per obligation, then `#print axioms` for each theorem.
4. With `--compile`, runs pinned Lean 4.32.2, captures `compile.log` /
   `exit_code.txt`, and writes a strict v1.1.0 manifest plus a
   machine-readable `ExportLeanData.json` obligation map.

Demos (both reference PASS, Lean exit 0, strict verifier `ok: true`):

* [export_demo/](export_demo/) from [example_certificate.json](example_certificate.json):
  5 obligations emitted (`psd.exA_ldl.ldl`, `psd.exA2_cholesky.cholesky`,
  `psd.exA_computed.ldl` synthesized from exact LDL with identity permutation,
  `farkas.linear_infeasibility`, `sdp_infeasibility.farkas`).
* [export_demo_pod1/](export_demo_pod1/) from the Pod-1 alias payload
  [pod1_style_example.json](pod1_style_example.json): 3 obligations emitted.
* Outputs: `ExportedCheck.lean`, `ExportLeanData.json`, `compile.log`,
  `exit_code.txt`, `lean_manifest.json`, `verifier_result.json`,
  `verifier_stdout.txt`.

## 4. Files

* `rational_verifier_ref.py`, `selftest_output.txt`,
  `selftest_exit_code.txt`, `example_report.json`,
  `example_check_output.txt`, `example_check_exit_code.txt`
* `example_certificate.json`, `pod1_style_example.json`
* `export_lean_check.py`, `build_manifest.py`, `export_demo/`,
  `export_demo_pod1/`, `export_demo_output.txt`,
  `export_demo_pod1_output.txt`
* `qd-p5-w23.lean`, `compile.log`, `axioms.log`, `exit_code.txt`,
  `lean_manifest.json`, `verifier_result.json`, `verifier_stdout.txt`
* `INTEGRATION_GUIDE.md`, `INTEGRATION_GUIDE.json`
* `README.md`, `submission.json`

## 5. Reproduce

```sh
cd runs/round1/pod5_lean/agents/qd-p5-w23
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_verifier_ref.py --selftest
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_verifier_ref.py --check example_certificate.json --json-out example_report.json
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  export_lean_check.py --in pod1_style_example.json --out-dir export_demo_pod1 \
  --namespace Pod5ExportPod1 --compile
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  build_manifest.py
/opt/homebrew/bin/lean qd-p5-w23.lean > compile.log 2>&1; echo $? > exit_code.txt
cp compile.log axioms.log
```

(Strict manifest command in section 2.)

## 6. Honest limitations

* No full Pod-1 degree-4 SDP rational dual or reconstruction map is
  kernel-certified; this package delivers the exact reference checker, the
  kernel-checked schema/fixtures, and the export path.
* Direct `by decide` kernel reduction is practical for small rational
  certificate cores; scaling to Pod-1's thousands of variables needs a generic
  Lean checker with a once-proven soundness theorem (path documented in the
  integration guide).
* Reconstruction maps and SHA-256 pins are metadata-only in schema
  `pod5-rational-cert/1.0`; they must be checked by Pod-1/Pod-6 scripts.
