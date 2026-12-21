# lq-p6-w13 — mandatory `--selftest` matrix and report contract

Task w13 (Pod 6 verifier, campaign `2026-12-21_144agent-lower-and-quantum-breakthrough`).
This directory is the only path written by this agent.

## Deliverables

- [`SELFTEST_SPEC.md`](SELFTEST_SPEC.md) — normative specification: CLI for
  `checks/verify_lower_and_quantum.py --selftest [--json-out PATH]`, verifier
  exit codes 0/1/2/3, deterministic stdout text format, JSON report contract,
  all five requirement areas, exact acceptance rules, evaluation precedence,
  tolerances, and integration checklist.
- [`selftest_matrix.json`](selftest_matrix.json) — canonical machine-readable
  matrix: **71 cases = 15 positive controls + 56 intentional failures**,
  including exact embedded fixtures (discrete points, rational torus points,
  NPA receipt overrides/deletions, POVM vector constructions, Lean
  source/log strings). Canonical SHA-256:
  `f1cf2690b68bf9ee93eda522b38afab73eb05cd1a79d1fe18b6e552f241a32b6`.
- [`selftest_report.schema.json`](selftest_report.schema.json) — closed JSON
  Schema (draft 2020-12) for the deterministic JSON summary report (`schema_version 1.0.0`).
- [`check_selftest_report.py`](check_selftest_report.py) — standalone,
  stdlib-only checker that validates a future `--selftest` JSON report against
  the matrix and schema. It also has `--selfcheck` (valid synthetic report +
  19 rejected mutants + consistent-failing-report gate test) and `--compare`
  (determinism of two reports ignoring the `environment` object).
- `submission.json` — campaign evidence-contract metadata.

## Coverage matrix

| Area | Positives | Intentional failures | Exact failure fixtures (primary codes) |
| :--- | ---: | ---: | :--- |
| discrete | 3 | 10 | duplicate point; `(0,0)-(1,1)` conflict; wrap `(0,0)-(6,6)` conflict; coordinate 7 out of range; float `1.5`; JSON boolean; `claimed_M` mismatch; wrong point length; `d=17`; missing points → `DISC_DUPLICATE_POINT`, `DISC_CONFLICT`, `DISC_COORDINATE_OUT_OF_RANGE`, `DISC_NON_INTEGER_COORDINATE`, `DISC_CLAIMED_M_MISMATCH`, `DISC_DIMENSION_MISMATCH`, `DISC_D_OUT_OF_RANGE`, `DISC_MALFORMED` |
| torus | 3 | 10 | near-conflict `0` vs `18/7` (cyclic distance `13/14<1`); non-reduced duplicate `1/2` vs `2/4`; JSON float `0.0`; decimal string `"0.5"`; `"1/0"`; endpoint `"7/2"`; negative `"-1/2"`; `claimed_M` mismatch; dimension mismatch; missing points → `TORUS_DISTANCE_CONFLICT`, `TORUS_DUPLICATE_POINT`, `TORUS_FLOAT_NOT_ALLOWED`, `TORUS_INVALID_RATIONAL`, `TORUS_OUT_OF_RANGE`, `TORUS_CLAIMED_M_MISMATCH`, `TORUS_DIMENSION_MISMATCH`, `TORUS_MALFORMED` |
| npa_clarabel | 3 | 15 | SCS-only solver; `optimal_inaccurate`; primal residual 1e-6; dual residual 1e-6; duality gap 0.199; primal eig −1e-5; dual eig −1e-5; missing receipt; receipt bound below dual objective; margin 5e-7 < 1e-6; dual bound 11.006916 ≥ threshold 11 (Θ(C7)² trap); level 3; missing localizers; block_dim 3; missing solver → `NPA_SOLVER_NOT_CLARABEL`, `NPA_STATUS_NOT_OPTIMAL`, `NPA_PRIMAL_RESIDUAL_EXCEEDS_TOL`, `NPA_DUAL_RESIDUAL_EXCEEDS_TOL`, `NPA_DUALITY_GAP_EXCEEDS_TOL`, `NPA_PRIMAL_NOT_PSD`, `NPA_DUAL_NOT_PSD`, `NPA_RECEIPT_MISSING`, `NPA_DUAL_RECEIPT_MISMATCH`, `NPA_DUAL_MARGIN_INSUFFICIENT`, `NPA_BOUND_NOT_BELOW_THRESHOLD`, `NPA_LEVEL_NOT_4`, `NPA_LOCALIZERS_MISSING`, `NPA_LOCALIZERS_INVALID`, `NPA_MALFORMED`. One positive runs a **live CLARABEL** tiny SDP through the same receipt validator. |
| povm_gram_orthogonality | 3 | 9 | orthogonality violation inner product 1; residual 2e-12 > 1e-12; inconsistent frames; non-PSD Gram `[[1,2],[2,1]]`; non-independent rank-deficient quantum Gram (claimed rank 3, actual frame rank 2); manifest falsely claims residual 0; message count mismatch; dimension mismatch; missing effects → `POVM_ORTHOGONALITY_RESIDUAL_EXCEEDS_TOL`, `POVM_FRAME_INCONSISTENT`, `POVM_GRAM_NOT_PSD`, `POVM_RANK_MISMATCH`, `POVM_CLAIMED_RESIDUAL_MISMATCH`, `POVM_MESSAGE_COUNT_MISMATCH`, `POVM_DIMENSION_MISMATCH`, `POVM_MALFORMED`. Valid positive control is the exact integer m=10 `C7⊠²` vector code (I = `[0,2,12,15,17,26,29,31,41,46]`, D=r=3); m=11 is covered only by an explicitly labelled toy empty-graph logic fixture, not a C7⊠² code. |
| lean_static_axioms | 3 | 12 | real `sorry`; `admit`; `axiom` declaration; `unsafe` definition; `native_decide`; missing claimed theorem declaration; axiom log `sorryAx`; `Lean.ofReduceBool`; missing log; truncated log; wrong theorem in log; extra axiom `badUserAxiom` → `LEAN_STATIC_SORRY`, `LEAN_STATIC_ADMIT`, `LEAN_STATIC_AXIOM_DECL`, `LEAN_STATIC_UNSAFE`, `LEAN_STATIC_NATIVE_DECIDE`, `LEAN_STATIC_THEOREM_MISSING`, `LEAN_AXIOM_FORBIDDEN`, `LEAN_AXIOM_LOG_MISSING`, `LEAN_AXIOM_LOG_MALFORMED`, `LEAN_AXIOM_LOG_THEOREM_MISMATCH`. Positive includes forbidden words only in comments/string literals to catch naive substring scanning. |

Full exact payloads and allowed codes are in [`selftest_matrix.json`](selftest_matrix.json).
`SELFTEST_SPEC.md` §3 is the human-readable normative listing.

## Commands and pass/fail evidence

All Python below is run with `CUDA_VISIBLE_DEVICES=""` and exactly
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Checker selfcheck (already run; see `EVIDENCE.txt` for captured output):

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w13/check_selftest_report.py --selfcheck
# SELFCHECK PASS synthetic_report_valid=1 invalid_mutants_rejected=19/19 consistent_failing_report_gated=1
# exit 0
```

Validate a future verifier report and (optionally) its determinism and script hash:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w13/check_selftest_report.py \
  REPORT.json --verifier checks/verify_lower_and_quantum.py
# exit 0: REPORT-OK ...
# exit 1: REPORT-GATE-FAIL ... (report conforms, selftest failed)
# exit 3: REPORT-INVALID ... (schema/contract violation)

CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  runs/round1/pod6_verifier/agents/lq-p6-w13/check_selftest_report.py \
  REPORT_RUN1.json --compare REPORT_RUN2.json
# exit 0: COMPARE-OK deterministic=yes ...
```

Checker exit codes: `0` valid and passing (or valid with `--allow-fail`, or
selfcheck pass, or compare equal), `1` valid report but gate failed (or
compare differs/selfcheck failed), `2` usage/I/O error, `3` schema/contract
violation.

## Findings / handoff notes

- The report schema is closed and float-free: only non-negative integer
  counts, strings, booleans, nulls, arrays and objects are allowed. Real
  measurements in receipts are fixed decimal strings parsed with
  `fractions.Fraction`. This prevents binary-float tolerance drift and makes
  repeated runs byte-deterministic outside the `environment` object.
- Mandatory NPA anti-trap: a healthy CLARABEL dual bound `11.006916...`
  (the Θ(C7)² level) must be **rejected** for an `alpha* ≤ 10` claim
  (`NPA_BOUND_NOT_BELOW_THRESHOLD`); only a verified dual bound below 11 with
  at least `1e-6` margin and explicit 2×2 clique localizer metadata passes.
- POVM verification must recompute residuals from explicit vectors/effects
  rather than trusting manifest claims; the false-claim fixture tests this.
- `--selftest` must not invoke Lean: Lean static scanning and `#print axioms`
  log parsing are tested on embedded text fixtures. A separate real-kernel
  check belongs to the full verifier's Lean mode.
- **Blockers:** none for this design task. The actual
  `checks/verify_lower_and_quantum.py` was not present at the time of writing
  (`checks/` contained only `README.md`), so no real verifier report exists
  yet; the checker and matrix are ready for the lead to integrate and validate
  the first implementation.
