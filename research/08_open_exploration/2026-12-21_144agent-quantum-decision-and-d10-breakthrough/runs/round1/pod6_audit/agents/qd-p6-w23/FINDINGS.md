# Findings — red-team audit of `checks/verify_rational_farkas.py`

Tested final: **v1.0.1**, sha256 `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`.
Core suite: 352/352 manifest core cases + 39/39 CLI core cases matched; no core
failures remain. Evidence: `results/results.json`, `results/raw/`.

## Resolved during Round 1 (found on v1.0.0, verified fixed in v1.0.1)

### F1 (CRITICAL, soundness + completeness) — `symmetric_psd_evidence` stale pivot row
v1.0.0 zeroed `A[i][r]` inside the r-loop while still using `A[i]` as the pivot
row for later trailing-row Schur updates. Lower-triangle entries went stale and
were read as `A[r][i]` at the next pivot, with two concrete consequences:

- **False acceptance of non-PSD slack**: `A_IND3 = [[1,1,-1],[1,2,0],[-1,0,1]]`
  (det = −1) was reported PSD (`2 positive pivots, 1 zero pivots`), so an
  `exclusion_certificate` for the feasible system `<A_IND3,X> = -1` was
  accepted (`ok=true, accepted=true`, exit 0).
- **False rejection of PSD slack**: `A_PSD3 = [[1,1,1],[1,2,2],[1,2,2]]`
  (rank 2; `(x1+x2+x3)^2+(x2+x3)^2`) was reported non-PSD (`negative_diagonal`,
  index 2, value −1), rejecting a valid Farkas certificate.
- Same function is used for feasibility blocks: indefinite 3x3 feasible blocks
  were likewise falsely accepted and PSD 3x3 blocks falsely rejected.

Reported to lead qd-pod6 with a repro; fixed in v1.0.1 by snapshotting the pivot
row (`pivot_row = A[i][:]`) and zeroing `A[i][r]` only after the r-loop, plus
added direct and exhaustive 3x3 principal-minor regression tests (729/729).

Regression fixtures now passing in this suite:
`pos_psd3_coupled_rank2`, `pos_psd3_second_regression`,
`pos_feasible_3x3_psd_rank2`, `neg_psd_3x3_indefinite_false_accept_probe`,
`neg_feasible_3x3_indefinite_false_accept_probe`, and the related 2x2/3x3
indefinite negatives.

### F2 — `--hash-system` uncaught `ValueError` on >4300-digit rational strings
v1.0.0 called `int()` on arbitrarily long rational strings; Python's 4300-digit
conversion limit raised an uncaught `ValueError`, producing a traceback on
stdout-less `--hash-system` instead of the deterministic JSON error report.
v1.0.1 wraps it; `cli_hash_system_huge_digit_string` now exits 1 with a clean
JSON error and no traceback. The manifest path `neg_huge_rational_string_5000`
also fails cleanly (`system.structure`, exit 1).

### F3 — `--scan-dir` on nonexistent/non-directory path exited 0 / `ok=true`
v1.0.0 recorded only a discovery substructure error and returned overall
success. v1.0.1 sets `discovery.errors`, `ok=false`, exit 1; verified by
`cli_scan_dir_missing_dir` and `cli_scan_dir_not_dir`.

## Remaining anomalies — all ADVISORY (hardening / leniency, not soundness)

The five cases below are marked `tier="advisory"` in `expected.json`; they do
not invalidate accepted certificates or affect core pass status.

### A1 — `certificate.psd_factors: null` is silently treated as absent
Manifest `fixtures/manifests/adv_factor_psd_factors_null.json`:
```json
{"certificate": {"kind": "infeasibility_farkas", "psd_factors": null}}
```
Observed: `ok=true, accepted=true, exit 0`, no failed checks.
Cause: `optional_factors = cert.get("psd_factors")` followed by
`if optional_factors is not None and not isinstance(optional_factors, dict)`.
Since `null` maps to `None`, the type check and completeness check are skipped.
Suggested hardening: if the key `"psd_factors"` is present and its value is not
a dict (including `null`), fail `psd_factors.object`; only absence should mean
"no explicit factors". Impact: low (factors are an optional extra proof; the
independent elimination PSD test still ran).

### A2/A3 — External system references are not confined to the manifest directory
- `adv_external_ref_path_traversal`: `system.path =
  "../escape_target_system.json"` with the correct raw-file sha256 of an
  existing file → observed `ok=true, accepted=true, exit 0`.
- `adv_external_ref_absolute_path`: absolute path outside the manifest
  directory with matching sha256 → observed accepted.

`_resolve_ref` simply does `base / ref` / `Path(ref)` with no containment
check. Because the content must still hash-match and parse as a valid system,
this is a low-severity sandbox/data-access hygiene issue rather than a proof
soundness issue. Suggested hardening if references should stay self-contained:
resolve and reject absolute paths or any `..` escape outside `manifest.parent`
(or the campaign root), while keeping sibling-subdirectory refs working.

### A4/A5 — `--scan-dir` silently skips malformed `.json` files and exits 0
- `cli_scan_dir_malformed_only`: directory containing only `{not json` →
  observed exit 0, `ok=true`, `summary.checked=0`,
  `discovery.scanned_json_files=1, skipped_json_files=1`.
- `cli_scan_dir_mixed_valid_malformed`: one valid manifest + one malformed
  `.json` → observed exit 0, `ok=true`, valid manifest accepted,
  `skipped_json_files=1`; the malformed file is invisible in the report.

`verify_paths` catches `(OSError, InputError)` during discovery and increments
`skipped_json_files`. Skipping clearly non-campaign JSON is intentional, but a
truncated/tampered `.json` that was meant to be a manifest is indistinguishable
from unrelated JSON. Suggested hardening (optional): treat unparseable `.json`
files in an explicitly requested `--scan-dir` as discovery errors (at least
surface their paths and set `ok=false`), or require an explicit
`--ignore-malformed` switch for skip semantics.

## Informational
- `target_check_hit`: 305/311 target-labelled negative core cases failed at the
  intended check name. The remaining 6 are raw top-level JSON non-objects
  (`[1,2,3]`, `null`, `"hello"`, `42`, `true`, `{}`) that were correctly
  rejected at `manifest.object` / `manifest.kind` rather than at `load`; the
  fixture's target label was simply narrower than the actual (valid) failure
  path.
- v1.0.0's `InputError` vs `internal_error` differences on malformed map /
  reduced_y entries are now clean `input_error`-style rejections; no
  tracebacks were observed in any of the 396 v1.0.1 runs.
