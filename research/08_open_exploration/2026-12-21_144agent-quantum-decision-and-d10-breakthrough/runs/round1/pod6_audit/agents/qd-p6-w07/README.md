# qd-p6-w07 — Rational Farkas manifest spec, mathematical review, reference fixtures

**Pod / seat:** Pod 6 (`pod6_audit`), worker `qd-p6-w07` (seat 7; roster `ROSTER.json`).
**Status:** **complete** (Round 1, pre-sync).
**Write scope:** only `runs/round1/pod6_audit/agents/qd-p6-w07/`. No edits to
`checks/` or any other path. No git, no installs, no `__pycache__`.

## Assignment

Design the manifest format and mathematics for `checks/verify_rational_farkas.py`
(lead `qd-pod6` owns the file): exact rational SDP data, rational PSD dual
witness / exact Farkas identity, explicit reduced→full reconstruction map with
canonical hashes, deterministic standalone recomputation; deliver SPEC.md
(formal schema, acceptance conditions, edge cases, reference example) and a
prototype. After the lead implemented the verifier, align exactly to the
implemented interface and audit it adversarially.

## Bottom line

- **Spec delivered and aligned to the final verifier**: `SPEC.md` matches
  `checks/verify_rational_farkas.py` **v1.0.1**, sha256
  `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`
  (74,265 bytes; `--schema` captured in `evidence/schema_v1_0_1.json`).
- **Critical soundness bug found in v1.0.0 and fixed in v1.0.1**: the exact-PSD
  oracle `symmetric_psd_evidence` zeroed pivot-row entries inside the
  trailing-row loop and could declare a non-PSD matrix PSD. Counterexample
  `A = [[2,1,2],[1,2,0],[2,0,2]]` (det = −2). v1.0.0's oracle returned PSD
  for `A`, making a bogus exclusion certificate for the feasible system
  `<A,X> = −1, X ⪰ 0` pass every check (feasible witness `X = ½uu^T`,
  `u = (−3,1,2)`). Fixed in v1.0.1 (pivot-row snapshot); the same fixture is
  now rejected (`failed_checks = ["psd.block:X"]`). The verbatim v1.0.0 oracle
  body monkeypatched into v1.0.1 accepts the manifest
  (`ok=true, accepted=true, dual_objective="-1"`), while unpatched v1.0.1
  rejects it: `evidence/psd_v1_0_0_oracle_repro.json`.
- **Independent verification on v1.0.1**:
  - `--selftest`: **47/47** manifest/parser cases; exhaustive 3×3 PSD check
    **729/729**; rational-parser and PSD unit tests pass
    (`evidence/selftest_v1_0_1.json`).
  - Independent PSD fuzz vs all-principal-minors ground truth and a separate
    corrected elimination (`prototype/exact_psd_reference.py`): exhaustive
    3×3 entries in {−1,0,1} **0/729** mismatches; 600 deterministic 4×4
    integer matrices **0/600** mismatches; reference implementation 0
    mismatches (`evidence/psd_fuzz_check_v1_0_1.json`).
  - 3 reference + 1 primal edge fixture accepted; 3 adversarial fixtures
    rejected; 1 metadata-gap fixture accepted (documented G3). All 8 expected
    verdicts match and all canonical hashes reproduced by `--hash-system`
    (`evidence/reference_checks.json`, `evidence/final_identity.json`).
- **Mathematical semantics verified** (SPEC §1, §5): Farkas identity
  `0 ≤ Σ_b ⟨S_b, X_b⟩ = y·rhs < 0`, free-variable stationarity, exact PSD via
  Schur-complement congruence; objective upper bounds encoded via a size-1 PSD
  threshold slack with exact gap theorem `T − β_dual = −obj/τ_dual > 0`
  (reference example: max x on [0,2], T=5/2, β_dual=2, gap 1/2).

## Remaining gaps (non-soundness; documented in SPEC §9; reported to lead)

| id | gap | recommendation |
|---|---|---|
| **G1** | **No semantic model binding.** `accepted=true` proves infeasibility of the manifest-supplied `system` only; verifier checks no graph/level/NPA/localizer fields, `target`/`source` are optional/unvalidated, hashes are self-hashes. | Pod-6 audit must bind `system` to the C7⊠C7 degree-4 clique-localizer model: pin builder script SHA-256, regenerate full system, compare `system_sha256`/`blocks_sha256`/`equations_sha256`, log `model_binding_verified` in `SYNC_01.json`. Recommend adding a mandatory `model` section + verifier gate in v1.1+. |
| **G2** | `reduced_system` is parsed and hash-checked but never used; `map`/`reduced_y` only enter via `y_full = map @ reduced_y`; the symmetry reduction itself is not verified. | Sound as-is (proof is on the full `system` with `y_full`); document scope, or add reduced-level Farkas + checked reduction map, or drop the decorative fields. `reduced_system` has no effect on `accepted`. |
| **G3** | Float tokens in unused metadata are accepted (`target`, ignored keys), though all parsed certificate data rejects floats. `no_floats_in_certificate` in `--schema` is literally true only for parsed data. | Reject JSON floats globally for `rational_farkas` manifests, or reword the flag. Cannot affect algebra/exact outputs. |
| **G4** | Dense coefficient blow-up replaced by optional sparse encoding in v1.0.1 (`{"sparse": [[i,j,rational],...]}`); PSD elimination remains dense O(n³) Fractions. | Use sparse encoding for the full system; `psd_factors` are additional evidence only (elimination still runs). No arbitrary caps. |
| **G5** | Docstring still says "Tool version 1.0.0" while `VERSION`/`--schema` report 1.0.1; `reconstruction` mandatory even for `feasibility_primal` (workaround: `reduced_y=[]`, `map=[[],…,[]]`, verified accepted). | Docstring fix; consider optional reconstruction for primal-only manifests. |
| **G6/G7/G8** | Hash canonicalization sensitive to rational-string spelling and dense-vs-sparse form; `L,D` factor requires full n×n `L`; no first-class objective-bound certificate kind (encoding pattern is producer-side). | Documented in SPEC §9; emit normalized rationals + fixed encoding. |

## Deliverables (relative to this directory)

| file | purpose |
|---|---|
| `SPEC.md` | Formal schema + mathematics + acceptance conditions + edge cases + reference examples + gaps + PSD postmortem + Hermitian realification guidance |
| `README.md` | this summary |
| `submission.json` | roster submission with hashes/findings |
| `prototype/exact_psd_reference.py` | independent exact PSD + exact LDL^T evidence (corrected elimination) |
| `prototype/psd_fuzz_check.py` | deterministic fuzz of verifier PSD oracle vs principal minors/reference |
| `prototype/edge_probe.py` | edge-behaviour probes (non-reduced rationals, sparse primal block, metadata float, target handling) |
| `prototype/psd_oracle_v1_0_0_repro.py` | verbatim v1.0.0 oracle body monkeypatched into v1.0.1: bogus manifest accepted under the bug, rejected on v1.0.1 |
| `reference/build_reference_examples.py` | deterministic builder for manifests + `INDEX.json` + systems |
| `reference/check_reference.py` | runs verifier `--hash-system` and `--manifest` on all fixtures |
| `reference/exclusion_reference.json` | exact symmetry-reduced Farkas exclusion (M size 2, s size 1, free u; y_full=(5/8,−3/8,−1), margin 1/4) |
| `reference/feasibility_primal_reference.json` | exact rational primal feasible point (M=[[1,1/2],[1/2,1]], s=1, u=0) |
| `reference/feasibility_primal_zero_map_edge.json` | R=0 reconstruction edge case for primal-only certificate |
| `reference/objective_gap_reference.json` | max x on [0,2], T=5/2 encoded with 1×1 slack block; margin/gap 1/2 |
| `reference/adversarial/*.json` | PSD-bug bogus exclusion (now rejected), non-PSD 2×2, zero objective, metadata float (gap G3) |
| `reference/systems/*.json`, `reference/INDEX.json` | extracted system files + canonical hashes |
| `evidence/*` | captures: schema, selftest, reference checks, 8-fixture verifier report, PSD fuzz, v1.0.0-oracle repro, edge probe, final identity |

## Key captured results (v1.0.1)

- verifier sha256 `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`
- selftest `ok=true, passed=47, failed=0, exhaustive_3x3_total=729, mismatches=0`
- fixtures: `exclusion_reference` accepted (obj −1/4, margin 1/4),
  `feasibility_primal_reference` accepted, `feasibility_primal_zero_map_edge`
  accepted, `objective_gap_reference` accepted (obj −1/2, margin 1/2);
  `psd_oracle_bug_bogus_exclusion` rejected, `nonpsd_2x2_rejected` rejected,
  `zero_objective_rejected` rejected; `metadata_float_...` accepted (G3).
- PSD fuzz: 0/729 exhaustive 3×3, 0/600 random 4×4 mismatches.

## Reproduction

```sh
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
CAMP="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
cd "$CAMP/runs/round1/pod6_audit/agents/qd-p6-w07"
"$PY" -B -W error "$CAMP/checks/verify_rational_farkas.py" --selftest
"$PY" -B -W error reference/build_reference_examples.py
"$PY" -B -W error reference/check_reference.py
"$PY" -B -W error prototype/psd_fuzz_check.py
"$PY" -B -W error prototype/edge_probe.py
"$PY" -B -W error "$CAMP/checks/verify_rational_farkas.py" --manifest reference/exclusion_reference.json
```

No `__pycache__` or binaries left. All findings were reported to lead
`qd-pod6`; the PSD counterexample was confirmed and fixed in v1.0.1.
