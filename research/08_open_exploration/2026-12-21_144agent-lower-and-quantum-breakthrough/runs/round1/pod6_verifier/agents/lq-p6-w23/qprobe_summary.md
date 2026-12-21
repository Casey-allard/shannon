# Adversarial quantum/Lean probe report — lq-p6-w23

- verifier sha256: `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
- cases: 57; flagged: 0

## Flagged

## Full matrix

| case | category | expected | verdict | ok | accepted | rc | flags |
|---|---|---|---|---|---|---:|---|
| npa_good_matrix | npa_valid | ok | accept | True | True | 0 |  |
| npa_good_eig_only | npa_note | ok | accept | True | True | 0 |  |
| npa_crash_shape_nested | npa_crash | reject | reject | False | False | 1 |  |
| npa_crash_shape_null | npa_crash | reject | reject | False | False | 1 |  |
| npa_lax_shape_strings | npa_lax | reject | reject | False | False | 1 |  |
| npa_lax_shape_f18 | npa_lax | reject | reject | False | False | 1 |  |
| npa_solver_backend_scs | npa_lax | reject | reject | False | False | 1 |  |
| npa_solvers_two | npa_invalid | reject | reject | False | False | 1 |  |
| npa_level_bool | npa_invalid | reject | reject | False | False | 1 |  |
| npa_residual_negative | npa_invalid | reject | reject | False | False | 1 |  |
| npa_missing_psd | npa_invalid | reject | reject | False | False | 1 |  |
| npa_missing_residuals | npa_invalid | reject | reject | False | False | 1 |  |
| npa_missing_definition | npa_invalid | reject | reject | False | False | 1 |  |
| npa_missing_objectives | npa_invalid | reject | reject | False | False | 1 |  |
| npa_missing_dual_receipt | npa_invalid | reject | reject | False | False | 1 |  |
| npa_gap_inconsistent | npa_invalid | reject | reject | False | False | 1 |  |
| npa_nonhermitian_matrix | npa_invalid | reject | reject | False | False | 1 |  |
| npa_nan_matrix | npa_invalid | reject | reject | False | False | 1 |  |
| npa_empty_matrix_no_eigs | npa_invalid | reject | reject | False | False | 1 |  |
| npa_str_matrix | npa_invalid | reject | reject | False | False | 1 |  |
| npa_eig_below_tol | npa_invalid | reject | reject | False | False | 1 |  |
| npa_claimed_min_mismatch | npa_invalid | reject | reject | False | False | 1 |  |
| povm_good_m10_control | povm_valid | ok | accept | True | False | 0 |  |
| povm_good_m2_rank2 | povm_valid | ok | accept | True | False | 0 |  |
| povm_good_vectors_only | povm_valid | ok | accept | True | False | 0 |  |
| povm_crash_vectors_unicode | povm_crash | reject | reject | False | False | 1 |  |
| povm_crash_rho_empty | povm_crash | reject | reject | False | False | 1 |  |
| povm_rho_nan | povm_invalid | reject | reject | False | False | 1 |  |
| povm_effects_nan | povm_invalid | reject | reject | False | False | 1 |  |
| povm_missing_rho | povm_invalid | reject | reject | False | False | 1 |  |
| povm_bad_data_path | povm_invalid | reject | reject | False | False | 1 |  |
| povm_wrong_sha | povm_invalid | reject | reject | False | False | 1 |  |
| povm_bad_graph | povm_invalid | reject | reject | False | False | 1 |  |
| povm_sites_dup | povm_invalid | reject | reject | False | False | 1 |  |
| povm_rank_bool | povm_invalid | reject | reject | False | False | 1 |  |
| povm_localdim_lt_rank | povm_invalid | reject | reject | False | False | 1 |  |
| povm_trace_two | povm_invalid | reject | reject | False | False | 1 |  |
| povm_negative_effect | povm_invalid | reject | reject | False | False | 1 |  |
| povm_m11_claim_with_m10_data | povm_invalid | reject | reject | False | False | 1 |  |
| povm_nonhermitian_effect | povm_invalid | reject | reject | False | False | 1 |  |
| lean_good | lean_valid | ok | accept | True | True | 0 |  |
| lean_bad_sorry_control | lean_invalid | reject | reject | False | False | 1 |  |
| lean_char_literal_bypass | lean_finding | reject | reject | False | False | 1 |  |
| lean_rawstring_bypass | lean_finding | reject | reject | False | False | 1 |  |
| lean_sorryax_identifier | lean_finding | reject | reject | False | False | 1 |  |
| lean_axiom_override | lean_finding | reject | reject | False | False | 1 |  |
| lean_axiom_override_reverse | lean_finding | reject | reject | False | False | 1 |  |
| lean_axioms_key_missing | lean_finding | reject | reject | False | False | 1 |  |
| lean_axioms_wrong_type | lean_finding | reject | reject | False | False | 1 |  |
| lean_version_4_32_20 | lean_finding | reject | reject | False | False | 1 |  |
| lean_version_14_32_2 | lean_finding | reject | reject | False | False | 1 |  |
| lean_claimed_mismatch | lean_invalid | reject | reject | False | False | 1 |  |
| lean_exit_nonzero | lean_invalid | reject | reject | False | False | 1 |  |
| lean_missing_file | lean_invalid | reject | reject | False | False | 1 |  |
| lean_bad_axiom_control | lean_invalid | reject | reject | False | False | 1 |  |
| lean_truncated_capture | lean_invalid | reject | reject | False | False | 1 |  |
| lean_unreadable_file | lean_crash | reject | reject | False | False | 1 |  |
