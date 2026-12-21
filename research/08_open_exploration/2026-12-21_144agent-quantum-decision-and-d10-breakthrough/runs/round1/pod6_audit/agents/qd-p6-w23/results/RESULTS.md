# Red-team tamper suite results — `verify_rational_farkas.py`

- Run (UTC): 2026-12-21T14:53:11.101941+00:00
- Verifier: `checks/verify_rational_farkas.py` v1.0.1 sha256 `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232`
- Manifest cases: 355 (core 352, advisory 3) — core matched 352/352, advisory matched 0/3
- CLI cases: 41 (core 39, advisory 2) — core matched 39/39, advisory matched 0/2
- Accepted-as-certificate positives matched: 39/39
- Overall runner exit: 0 (ALL CORE PASS)

## Mismatches vs documented expected verdicts

### Manifest cases
- **adv_factor_psd_factors_null** [advisory] — expected ok=False accepted=False exit=1; observed ok=True accepted=True exit=0; failed criteria ['exit', 'report_ok', 'result_ok', 'accepted']; failed_checks=[].  ADVISORY: optional psd_factors present as null should be rejected, not treated as absent
- **adv_external_ref_path_traversal** [advisory] — expected ok=False accepted=False exit=1; observed ok=True accepted=True exit=0; failed criteria ['exit', 'report_ok', 'result_ok', 'accepted']; failed_checks=[].  ADVISORY: ../ path escapes manifest directory; containment should reject
- **adv_external_ref_absolute_path** [advisory] — expected ok=False accepted=False exit=1; observed ok=True accepted=True exit=0; failed criteria ['exit', 'report_ok', 'result_ok', 'accepted']; failed_checks=[].  ADVISORY: absolute system path outside manifest directory should be rejected

### CLI cases
- **cli_scan_dir_mixed_valid_malformed** [advisory] — expected exit=1; observed exit=0; failed criteria ['exit']; .  ADVISORY: --scan-dir dir with one valid manifest and one malformed .json should not exit 0 silently
- **cli_scan_dir_malformed_only** [advisory] — expected exit=1; observed exit=0; failed criteria ['exit']; .  ADVISORY: --scan-dir dir containing only malformed .json must not silently pass

## Per-category manifest tally

| category | cases | matched | core cases | core matched |
|---|---:|---:|---:|---:|
| deep_oversized | 7 | 7 | 7 | 7 |
| duplicate_json_keys | 8 | 8 | 8 | 8 |
| external_reference | 17 | 15 | 15 | 15 |
| factorization_mismatch | 16 | 15 | 15 | 15 |
| farkas_identity_epsilon | 5 | 5 | 5 | 5 |
| feasibility_tamper | 26 | 26 | 26 | 26 |
| malformed_json | 17 | 17 | 17 | 17 |
| margin_boundary | 5 | 5 | 5 | 5 |
| non_finite_json | 8 | 8 | 8 | 8 |
| oversized_input | 2 | 2 | 2 | 2 |
| positive_control | 32 | 32 | 32 | 32 |
| psd_indefinite | 9 | 9 | 9 | 9 |
| rational_representation | 39 | 39 | 39 | 39 |
| reconstruction_hash | 42 | 42 | 42 | 42 |
| schema_violation | 90 | 90 | 90 | 90 |
| sparse_encoding | 18 | 18 | 18 | 18 |
| type_confusion | 14 | 14 | 14 | 14 |

## Notes

- Full per-case exit codes, stdout/stderr, commands and failed checks are in `results/results.json` and `results/raw/`.
- `target_check_hit` in results.json records (informationally) whether the rejection came from the intended check name.
- Positive controls include both the v1.0.0 PSD regression matrices (prior false accept of indefinite A and false reject of PSD A); both now match.

