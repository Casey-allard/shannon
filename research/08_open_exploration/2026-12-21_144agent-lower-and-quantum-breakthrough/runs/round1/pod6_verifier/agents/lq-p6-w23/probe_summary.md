# Adversarial probe report — lq-p6-w23

- verifier: `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/checks/verify_lower_and_quantum.py`
- verifier sha256: `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` (152308 bytes)
- chosen CLI template: `['--witness', '{PATH}']`
- selftest: rc=0 timeout=False deterministic=True elapsed=0.953s
- cases: 110; flagged: 0; verdicts: {'accept': 27, 'reject': 83}
- flags: {}
- side effects: checks_dir_unchanged=True escape_file_created=False agent_dir_unexpected=[]

## Flagged cases

None.
## Full matrix

| case | group | expected | verdict | rc | det | flags |
|---|---|---|---|---:|---|---|
| d1_valid_3 | discrete_valid | accept | accept | 0 | True |  |
| d2_valid_line7 | discrete_valid | accept | accept | 0 | True |  |
| d2_noncyclic_ok_wrap | discrete_valid | accept | accept | 0 | True |  |
| d2_sparse_ok | discrete_valid | accept | accept | 0 | True |  |
| d2_coord2_ok | discrete_valid | accept | accept | 0 | True |  |
| d5_valid_49 | discrete_valid | accept | accept | 0 | True |  |
| d6_valid_343 | discrete_valid | accept | accept | 0 | True |  |
| d8_valid_2401 | discrete_perf | accept | accept | 0 | True |  |
| d16_single | discrete_perf | accept | accept | 0 | True |  |
| d16_two | discrete_perf | accept | accept | 0 | True |  |
| extra_unknown_field | discrete_valid | accept | accept | 0 | True |  |
| traversal_wid | path | accept | accept | 0 | True |  |
| d2_wrap_conflict | discrete_conflict | reject | reject | 1 | True |  |
| d2_wrap_conflict_x | discrete_conflict | reject | reject | 1 | True |  |
| d2_near_conflict | discrete_conflict | reject | reject | 1 | True |  |
| d2_dup | discrete_conflict | reject | reject | 1 | True |  |
| d3_single_coord_conflict | discrete_conflict | reject | reject | 1 | True |  |
| d2_big_conflict_last_pair | discrete_conflict | reject | reject | 1 | True |  |
| d_mismatch_high | discrete_schema | reject | reject | 1 | True |  |
| d_mismatch_low | discrete_schema | reject | reject | 1 | True |  |
| d_claimed_zero | discrete_schema | reject | reject | 1 | True |  |
| d_claimed_negative | discrete_schema | reject | reject | 1 | True |  |
| d_claimed_str | discrete_schema | reject | reject | 1 | True |  |
| d_out_of_range_neg | discrete_schema | reject | reject | 1 | True |  |
| d_out_of_range_7 | discrete_schema | reject | reject | 1 | True |  |
| d_float_coord | discrete_schema | reject | reject | 1 | True |  |
| d_bool_coord | discrete_schema | reject | reject | 1 | True |  |
| d_str_coord | discrete_schema | reject | reject | 1 | True |  |
| d_null_coord | discrete_schema | reject | reject | 1 | True |  |
| d_wrong_dim_short | discrete_schema | reject | reject | 1 | True |  |
| d_wrong_dim_long | discrete_schema | reject | reject | 1 | True |  |
| d_zero | discrete_schema | reject | reject | 1 | True |  |
| d_17 | discrete_schema | reject | reject | 1 | True |  |
| d_bool | discrete_schema | reject | reject | 1 | True |  |
| d_float | discrete_schema | reject | reject | 1 | True |  |
| d_str | discrete_schema | reject | reject | 1 | True |  |
| d_points_not_list | discrete_schema | reject | reject | 1 | True |  |
| d_point_not_list | discrete_schema | reject | reject | 1 | True |  |
| d_points_empty_wrong_claim | discrete_schema | reject | reject | 1 | True |  |
| d_huge_coord | discrete_schema | reject | reject | 1 | True |  |
| d_kind_wrong | discrete_schema | reject | reject | 1 | True |  |
| d_kind_missing | discrete_schema | reject | reject | 1 | True |  |
| d_missing_points | discrete_schema | reject | reject | 1 | True |  |
| d_nan_coord | raw | reject | reject | 1 | True |  |
| d_inf_claimed | raw | reject | reject | 1 | True |  |
| t1_valid_3 | torus_valid | accept | accept | 0 | True |  |
| t1_valid_rational | torus_valid | accept | accept | 0 | True |  |
| t1_boundary_1 | torus_valid | accept | accept | 0 | True |  |
| t1_boundary_5_2 | torus_valid | accept | accept | 0 | True |  |
| t1_exact_one_huge_den | torus_valid | accept | accept | 0 | True |  |
| t1_int_numeric | torus_valid | accept | accept | 0 | True |  |
| t2_valid_diag | torus_valid | accept | accept | 0 | True |  |
| t2_valid_max_coord | torus_valid | accept | accept | 0 | True |  |
| t2_valid_5 | torus_valid | accept | accept | 0 | True |  |
| t_extra_unknown_field | torus_valid | accept | accept | 0 | True |  |
| t7_intpath_valid_2187 | torus_large | accept | accept | 0 | True |  |
| t7_intpath_wrap_conflict_2187 | torus_large | reject | reject | 1 | True |  |
| t7_intpath_bigint_valid_2187 | torus_large | accept | accept | 0 | True |  |
| t7_intpath_hugedenom_valid_2187 | torus_large | accept | accept | 0 | True |  |
| t1_wrap_conflict | torus_conflict | reject | reject | 1 | True |  |
| t1_wrap_conflict_2 | torus_conflict | reject | reject | 1 | True |  |
| t1_near_conflict | torus_conflict | reject | reject | 1 | True |  |
| t1_epsilon_below | torus_conflict | reject | reject | 1 | True |  |
| t1_dup_diff_repr | torus_conflict | reject | reject | 1 | True |  |
| t2_all_coords_small | torus_conflict | reject | reject | 1 | True |  |
| t2_all_coords_wrap_small | torus_conflict | reject | reject | 1 | True |  |
| t2_dup | torus_conflict | reject | reject | 1 | True |  |
| t2_last_pair_conflict | torus_conflict | reject | reject | 1 | True |  |
| t_mismatch | torus_schema | reject | reject | 1 | True |  |
| t_empty | torus_schema | reject | reject | 1 | True |  |
| t_float_numeric | torus_schema | reject | reject | 1 | True |  |
| t_float_zero | torus_schema | reject | reject | 1 | True |  |
| t_bool | torus_schema | reject | reject | 1 | True |  |
| t_decimal_string | torus_schema | reject | reject | 1 | True |  |
| t_sci_string | torus_schema | reject | reject | 1 | True |  |
| t_out_neg | torus_schema | reject | reject | 1 | True |  |
| t_out_half | torus_schema | reject | reject | 1 | True |  |
| t_out_4 | torus_schema | reject | reject | 1 | True |  |
| t_neg_denom | torus_schema | reject | reject | 1 | True |  |
| t_wrong_dim | torus_schema | reject | reject | 1 | True |  |
| t_d_zero | torus_schema | reject | reject | 1 | True |  |
| t_d_17 | torus_schema | reject | reject | 1 | True |  |
| t_d_bool | torus_schema | reject | reject | 1 | True |  |
| t_d_float | torus_schema | reject | reject | 1 | True |  |
| t_kind_wrong | torus_schema | reject | reject | 1 | True |  |
| t_nan_string | torus_schema | reject | reject | 1 | True |  |
| t_zero_denom | torus_schema | reject | reject | 1 | True |  |
| t_empty_string | torus_schema | reject | reject | 1 | True |  |
| t_garbage_string | torus_schema | reject | reject | 1 | True |  |
| t_double_slash | torus_schema | reject | reject | 1 | True |  |
| t_huge_num | torus_schema | reject | reject | 1 | True |  |
| t_points_not_list | torus_schema | reject | reject | 1 | True |  |
| t_point_not_list | torus_schema | reject | reject | 1 | True |  |
| t_whitespace_string | robust | robust | reject | 1 | True |  |
| t_plus_sign | robust | robust | accept | 0 | True |  |
| t_nan_token | raw | reject | reject | 1 | True |  |
| t_inf_token | raw | reject | reject | 1 | True |  |
| malformed_truncated | io | reject | reject | 1 | True |  |
| malformed_empty | io | reject | reject | 1 | True |  |
| malformed_array | io | reject | reject | 1 | True |  |
| malformed_null | io | reject | reject | 1 | True |  |
| malformed_nonutf8 | io | reject | reject | 1 | True |  |
| malformed_trailing | io | reject | reject | 1 | True |  |
| top_level_empty_obj | io | reject | reject | 1 | True |  |
| unknown_kind | io | reject | reject | 1 | True |  |
| nonexistent_path | io_extra | reject | reject | 1 | True |  |
| directory_path | io_extra | reject | reject | 1 | True |  |
| non_json_extension | io_extra | reject | reject | 1 | True |  |
| symlink_to_valid | io_extra | robust | accept | 0 | True |  |
| symlink_broken | io_extra | reject | reject | 1 | True |  |
