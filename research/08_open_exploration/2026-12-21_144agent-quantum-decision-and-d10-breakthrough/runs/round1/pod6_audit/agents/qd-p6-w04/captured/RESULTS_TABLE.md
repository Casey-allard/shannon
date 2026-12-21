# qd-p6-w04 npa_degree4 adversarial fixture results

verifier sha256: `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` (pinned ok: True)
fixtures: 150; matched expectations: 150/150
expected accepted certificates: 23; observed: 23
expected ok=true: 26; observed: 26
batch ok: True; determinism: True; hygiene ok: True
selftest: 64/64 (exit 0)

| fixture | category | exit | ok | accepted | status | failed_checks | matched |
| :--- | :--- | ---: | :--- | :--- | :--- | :--- | :--- |
| `len_claim_006_nonstring_type_upper_prose` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_claim_007_missing_type_upper_prose` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_mat_008_dtype_omitted` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_obj_010_claimed_gap_non_numeric_ignored` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_receipt_025_threshold_omitted_defaults_11` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_res_013_top_level_aliases_only` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_solver_018_prose_scs_only_ignored` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `len_tmat_004_valid_extra_matrix` | leniency_probe | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `neg_claim_001_lower` | claim_type | 0 | True | False | checks_passed_non_certificate | (none) | YES |
| `neg_claim_002_diagnostic` | claim_type | 0 | True | False | checks_passed_non_certificate | (none) | YES |
| `neg_claim_003_invalid_string` | claim_type | 1 | False | False | rejected | schema.claim_type | YES |
| `neg_claim_004_missing_type_and_claim` | claim_type | 0 | True | False | checks_passed_non_certificate | (none) | YES |
| `neg_claim_005_empty_string` | claim_type | 1 | False | False | rejected | schema.claim_type | YES |
| `neg_json_001_duplicate_key` | schema_tamper | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_json_002_trailing_garbage` | schema_tamper | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_json_003_invalid_utf8` | schema_tamper | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_json_004_empty_file` | schema_tamper | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_json_005_non_object_list` | schema_tamper | 1 | False | False | rejected | schema.kind | YES |
| `neg_level_001_value3` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_002_npa_level5_only` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_003_bool_true` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_004_float_4_0` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_005_string_4` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_006_missing` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_007_definition_moment_degree3` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_008_mixed_degree2` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_009_definition_npa_degree5` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_level_010_definition_level3` | level | 1 | False | False | rejected | degree.level_4, degree.all_level_fields_consistent_4 | YES |
| `neg_mat_001_missing_path` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].path, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_002_nonexistent_file` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].exists, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_003_hash_mismatch` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].sha256 | YES |
| `neg_mat_004_hash_uppercase` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].sha256 | YES |
| `neg_mat_005_wrong_shape_declared` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].shape | YES |
| `neg_mat_006_malformed_shape` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].shape | YES |
| `neg_mat_007_wrong_dtype_declared` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].dtype | YES |
| `neg_mat_009_string_array_dtype` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].numeric_dtype, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_010_ndim_1d` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].ndim, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_011_empty_0x2` | matrix | 1 | False | False | rejected | dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_012_nonhermitian` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].hermitian, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_013_nan_entries` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].finite, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_014_nonpsd` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].psd | YES |
| `neg_mat_015_min_eig_claim_mismatch` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].min_eigenvalue_match | YES |
| `neg_mat_016_min_eig_claim_non_numeric` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].min_eigenvalue_match | YES |
| `neg_mat_017_unsupported_suffix` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].format, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_018_npz_wrong_key` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].npz_key, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_019_npz_ambiguous_no_key` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].npz_key, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_020_npz_dataset_3d` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].ndim, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_021_corrupt_npy_load` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].load, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_mat_022_object_array_pickle` | matrix | 1 | False | False | rejected | dual_receipt.matrix[0].load, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_obj_001_primal_missing` | objectives | 1 | False | False | rejected | objectives.primal | YES |
| `neg_obj_002_dual_missing` | objectives | 1 | False | False | rejected | objectives.dual, dual_receipt.claimed_dual_objective_matches | YES |
| `neg_obj_003_primal_string` | objectives | 1 | False | False | rejected | objectives.primal | YES |
| `neg_obj_004_dual_bool` | objectives | 1 | False | False | rejected | objectives.dual, dual_receipt.claimed_dual_objective_matches | YES |
| `neg_obj_005_both_non_numeric` | objectives | 1 | False | False | rejected | objectives.primal, objectives.dual, dual_receipt.claimed_dual_objective_matches | YES |
| `neg_obj_006_actual_gap_too_large` | objectives | 1 | False | False | rejected | objectives.primal_dual_agreement | YES |
| `neg_obj_007_claimed_gap_too_small` | objectives | 1 | False | False | rejected | objectives.primal_dual_gap_consistent | YES |
| `neg_obj_008_claimed_gap_mismatch_zero_actual` | objectives | 1 | False | False | rejected | objectives.primal_dual_gap_consistent | YES |
| `neg_obj_009_gap_alias_mismatch` | objectives | 1 | False | False | rejected | objectives.gap_consistent | YES |
| `neg_psd_001_below_tol` | psd_min_eigenvalues | 1 | False | False | rejected | psd.min_eigenvalues_bounded | YES |
| `neg_psd_002_just_below_tol` | psd_min_eigenvalues | 1 | False | False | rejected | psd.min_eigenvalues_bounded | YES |
| `neg_psd_003_empty_object` | psd_min_eigenvalues | 1 | False | False | rejected | psd.min_eigenvalues_bounded | YES |
| `neg_psd_004_missing_key` | psd_min_eigenvalues | 1 | False | False | rejected | psd.min_eigenvalues_bounded | YES |
| `neg_psd_005_string_with_valid_other` | psd_min_eigenvalues | 1 | False | False | rejected | psd.entries_numeric | YES |
| `neg_psd_006_all_non_numeric` | psd_min_eigenvalues | 1 | False | False | rejected | psd.entries_numeric, psd.min_eigenvalues_bounded | YES |
| `neg_psd_007_bool` | psd_min_eigenvalues | 1 | False | False | rejected | psd.entries_numeric, psd.min_eigenvalues_bounded | YES |
| `neg_psd_008_list_only` | psd_min_eigenvalues | 1 | False | False | rejected | psd.min_eigenvalues_bounded | YES |
| `neg_psd_009_nested_list_below_tol` | psd_min_eigenvalues | 1 | False | False | rejected | psd.min_eigenvalues_bounded | YES |
| `neg_psd_010_nan_raw_json` | psd_min_eigenvalues | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_receipt_001_null` | dual_receipt | 1 | False | False | rejected | dual_receipt.present | YES |
| `neg_receipt_002_absent_key` | dual_receipt | 1 | False | False | rejected | dual_receipt.present | YES |
| `neg_receipt_003_wrong_type_list` | dual_receipt | 1 | False | False | rejected | dual_receipt.present | YES |
| `neg_receipt_004_empty_object` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalue_data_present | YES |
| `neg_receipt_005_claims_without_eig_data` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalue_data_present | YES |
| `neg_receipt_006_matrices_not_list` | dual_receipt | 1 | False | False | rejected | dual_receipt.matrices_list, dual_receipt.eigenvalue_data_present, dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_receipt_007_eigenvalues_empty` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalues_numeric, dual_receipt.eigenvalue_data_present | YES |
| `neg_receipt_008_eigenvalues_scalar` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalues_numeric, dual_receipt.eigenvalue_data_present | YES |
| `neg_receipt_009_eigenvalues_with_nonnumeric` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalues_numeric | YES |
| `neg_receipt_010_eigenvalues_negative` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalues_psd | YES |
| `neg_receipt_011_eigenvalues_just_below_tol` | dual_receipt | 1 | False | False | rejected | dual_receipt.eigenvalues_psd | YES |
| `neg_receipt_012_claimed_min_mismatch` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_receipt_013_claimed_min_non_numeric` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_receipt_014_claimed_dual_mismatch` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_dual_objective_matches | YES |
| `neg_receipt_015_claimed_dual_non_numeric` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_dual_objective_matches | YES |
| `neg_receipt_016_threshold_below_dual` | dual_receipt | 1 | False | False | rejected | dual_receipt.positive_margin_to_threshold | YES |
| `neg_receipt_017_margin_below_1e-6` | dual_receipt | 1 | False | False | rejected | dual_receipt.positive_margin_to_threshold | YES |
| `neg_receipt_018_threshold_non_numeric` | dual_receipt | 1 | False | False | rejected | dual_receipt.threshold_numeric | YES |
| `neg_receipt_019_threshold_bool` | dual_receipt | 1 | False | False | rejected | dual_receipt.threshold_numeric | YES |
| `neg_receipt_020_margin_claim_mismatch` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_margin_matches | YES |
| `neg_receipt_021_margin_claim_non_numeric` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_margin_matches | YES |
| `neg_receipt_022_claimed_bound_inconsistent` | dual_receipt | 1 | False | False | rejected | claim.claimed_bound_consistent | YES |
| `neg_receipt_023_claimed_bound_non_numeric` | dual_receipt | 1 | False | False | rejected | claim.claimed_bound_consistent | YES |
| `neg_receipt_024_mixed_min_mismatch` | dual_receipt | 1 | False | False | rejected | dual_receipt.claimed_min_eigenvalue_matches | YES |
| `neg_res_001_primal_gt_tol` | residuals | 1 | False | False | rejected | residuals.bounded | YES |
| `neg_res_002_dual_gt_tol` | residuals | 1 | False | False | rejected | residuals.bounded | YES |
| `neg_res_003_negative_primal` | residuals | 1 | False | False | rejected | residuals.bounded | YES |
| `neg_res_004_negative_dual` | residuals | 1 | False | False | rejected | residuals.bounded | YES |
| `neg_res_005_nonnumeric_string` | residuals | 1 | False | False | rejected | residuals.entries_numeric, residuals.primal_and_dual_present, residuals.bounded | YES |
| `neg_res_006_missing_dual` | residuals | 1 | False | False | rejected | residuals.primal_and_dual_present, residuals.bounded | YES |
| `neg_res_007_empty_object` | residuals | 1 | False | False | rejected | residuals.primal_and_dual_present, residuals.bounded | YES |
| `neg_res_008_key_missing` | residuals | 1 | False | False | rejected | residuals.primal_and_dual_present, residuals.bounded | YES |
| `neg_res_009_bool_primal` | residuals | 1 | False | False | rejected | residuals.entries_numeric, residuals.primal_and_dual_present, residuals.bounded | YES |
| `neg_res_010_nested_nonnumeric` | residuals | 1 | False | False | rejected | residuals.entries_numeric, residuals.bounded | YES |
| `neg_res_011_top_max_gt_tol` | residuals | 1 | False | False | rejected | residuals.bounded | YES |
| `neg_res_012_top_primal_only` | residuals | 1 | False | False | rejected | residuals.primal_and_dual_present, residuals.bounded | YES |
| `neg_res_014_nan_raw_json` | residuals | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_res_015_infinity_raw_json` | residuals | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_res_016_overflow_1e999_raw` | residuals | 1 | False | False | rejected | json.strict_parse | YES |
| `neg_schema_001_manifest_kind_unknown` | schema_tamper | 1 | False | False | rejected | schema.kind | YES |
| `neg_schema_002_manifest_kind_missing` | schema_tamper | 1 | False | False | rejected | schema.kind | YES |
| `neg_schema_003_claim_id_missing` | schema_tamper | 1 | False | False | rejected | schema.claim_id | YES |
| `neg_schema_004_claim_id_whitespace` | schema_tamper | 1 | False | False | rejected | schema.claim_id | YES |
| `neg_schema_005_definition_empty_object` | schema_tamper | 1 | False | False | rejected | schema.definition | YES |
| `neg_schema_006_definition_empty_string` | schema_tamper | 1 | False | False | rejected | schema.definition | YES |
| `neg_schema_007_definition_empty_list` | schema_tamper | 1 | False | False | rejected | schema.definition | YES |
| `neg_schema_008_definition_missing` | schema_tamper | 1 | False | False | rejected | schema.definition | YES |
| `neg_solver_001_scs_primary` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_002_unknown_mosek` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_003_missing_solver` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_004_top_scs_only_flag` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_005_top_only_scs_flag` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_006_top_scs_only_claim_flag` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_007_nested_scs_only_flag` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_008_nested_only_scs_flag` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_009_hidden_backend_scs` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_010_solvers_used_list` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_011_solver_list_with_scs` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_solver_012_status_missing` | solver | 1 | False | False | rejected | solver.status_decisive | YES |
| `neg_solver_013_status_max_iter` | solver | 1 | False | False | rejected | solver.status_decisive | YES |
| `neg_solver_014_status_feasible` | solver | 1 | False | False | rejected | solver.status_decisive | YES |
| `neg_solver_015_nested_bad_overrides_top_good` | solver | 1 | False | False | rejected | solver.status_decisive | YES |
| `neg_solver_016_top_status_bad` | solver | 1 | False | False | rejected | solver.status_decisive | YES |
| `neg_solver_017_second_solver_name_scs` | solver | 1 | False | False | rejected | solver.clarabel_only | YES |
| `neg_tmat_001_nonpsd` | matrix | 1 | False | False | rejected | matrix[0].psd | YES |
| `neg_tmat_002_bad_hash` | matrix | 1 | False | False | rejected | matrix[0].sha256 | YES |
| `neg_tmat_003_matrices_not_list` | matrix | 1 | False | False | rejected | matrices.list | YES |
| `pos_001_baseline_upper` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_002_receipt_eigenvalues_only` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_003_npz_keyed_matrix` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_004_solver_lowercase_clarabel` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_005_alt_level_key_npa_level` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_006_alt_top_level_objectives_solver` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_007_boundary_tolerances` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_008_claimed_bound_consistent` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_009_alternative_definition_keys` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_010_claim_type_case_whitespace` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_011_psd_nested_lists` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_012_receipt_eigenvalues_boundary` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_013_solver_optimal_inaccurate` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_014_receipt_mixed_consistent` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
| `pos_015_nonzero_tiny_gap_consistent` | positive_control | 0 | True | True | verified_upper_exclusion | (none) | YES |
