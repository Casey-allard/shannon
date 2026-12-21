# Captured pinned-verifier results (qd-p6-w03 continuous_torus adversarial suite)

Pinned verifier: `checks/verify_lower_and_quantum.py` v1.1.0, sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`.
Fixtures: 129 (expected accept 29, expected reject 100).
All per-fixture assertions passed: **True**.

| fixture | category | expected | exit | accepted | failed_checks (actual = expected) | result |
|---|---|---|---:|---|---|---|
| `acc_d1_M1_single_zero_string` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M1_single_json_int_3` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M2_exact_dist_1` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M2_exact_wrap_boundary_5_2` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M2_json_ints` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M2_huge_denominator_above_boundary` | huge_denominator | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M2_huge_denominator_wrap_above_boundary` | huge_denominator | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M3_integers_0_1_2` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M3_tight_wrap_0_1_5_2` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d1_M3_thirds_wrap` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M2_asymmetric_far_only_one_coord` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M2_asymmetric_far_only_wrap_coord` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M2_diagonal_7_4` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M2_exact_opposite_boundary` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M2_noncanonical_exact_strings` | format_tolerance | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M2_json_int_and_string_mix` | format_tolerance | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M4_grid_corners` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M9_product_integers` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d2_M9_product_rational_sevenths` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d3_M2_one_far_coord` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d3_M2_boundary_coord_and_far` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d3_M27_product_boundary_values` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d3_M27_product_thirds` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d4_M81_product_integers` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d6_M2_far_only_last_coord` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_d6_M729_int64_lcm_boundary` | large_M_integer_lcm | ACCEPT | 0 | True | — | PASS |
| `acc_d5_M243_bigint_lcm_huge_denom` | large_M_integer_lcm | ACCEPT | 0 | True | — | PASS |
| `acc_d16_M1_single_point` | accept_boundary | ACCEPT | 0 | True | — | PASS |
| `acc_notes_string_and_extra_fields` | format_tolerance | ACCEPT | 0 | True | — | PASS |
| `rej_d1_conflict_below_one_999999_1000000` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d1_conflict_wrap_side_2501_1000` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d1_M4_pigeonhole_conflict` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d1_conflict_beyond_float_precision` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d1_conflict_wrap_beyond_float_precision` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d2_conflict_both_coords_below_one` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d2_conflict_wrap_both_coords` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d2_conflict_wrap_second_coord_only` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d2_M10_dense_grid_plus_interior` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d2_boundary_broken_by_micro_shift` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d2_huge_denominator_conflict_both_coords` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d3_conflict_near_center` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d3_conflict_wrap_one_coord` | conflict_strictly_below_one | REJECT | 1 | False | conflict_certificate | PASS |
| `rej_d5_M243_bigint_lcm_huge_denom_conflict` | conflict_strictly_below_one | REJECT | 1 | False | fraction_crosscheck_sample, conflict_certificate | PASS |
| `rej_d6_M729_int64_lcm_conflict` | conflict_strictly_below_one | REJECT | 1 | False | fraction_crosscheck_sample, conflict_certificate | PASS |
| `rej_float_json_0_5` | format_float | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_float_json_1_0` | format_float | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_float_json_0_0` | format_float | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_raw_scientific_json_1e0_float` | format_float | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_decimal_string_0_5` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_decimal_string_1_0` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_decimal_string_dot5` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_scientific_string_1e0` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_zero_denominator_1_0` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_zero_denominator_0_0` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_negative_denominator_1_over_neg2` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_positive_sign_denominator_1_over_plus2` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_negative_numerator` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_space_around_slash` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_leading_space` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_trailing_space` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_trailing_newline_fraction` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_trailing_newline_integer` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_double_slash` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_empty_string` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_missing_denominator` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_missing_numerator` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_parentheses` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_underscore` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_unicode_arabic_indic_digits` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_malformed_fullwidth_digits` | format_string | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_string_NaN` | nan_inf | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_string_Infinity` | nan_inf | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_string_neg_Infinity` | nan_inf | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_string_inf_lowercase` | nan_inf | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_string_nan_lowercase` | nan_inf | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_negative_tiny_beyond_float_precision` | range | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_just_above_7_over_2_huge_denominator` | range | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_half_open_upper_endpoint_7_over_2` | range | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_negative_json_int` | range | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_json_int_4_out_of_range` | range | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_huge_json_int_out_of_range` | huge_denominator | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_raw_json_NaN_token` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_raw_json_Infinity_token` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_raw_json_neg_Infinity_token` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_raw_json_overflow_1e400` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_raw_json_duplicate_key` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_raw_json_trailing_comma` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_invalid_utf8` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_raw_json_bom` | strict_json | REJECT | 1 | False | json.strict_parse | PASS |
| `rej_d_zero` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_d_negative` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_d_17_above_max` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_d_missing` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_d_float_2_0` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_d_string_2` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_d_bool_true` | dimension_schema | REJECT | 1 | False | schema.d | PASS |
| `rej_point_too_short` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_point_too_long` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_point_not_list_string` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_point_coordinate_null` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_point_coordinate_bool_true` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_point_coordinate_list` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_point_coordinate_object` | dimension_schema | REJECT | 1 | False | schema.coords_exact_rational_in_range | PASS |
| `rej_points_not_list_object` | dimension_schema | REJECT | 1 | False | schema.points_list | PASS |
| `rej_points_missing` | dimension_schema | REJECT | 1 | False | schema.points_list | PASS |
| `rej_missing_kind` | dispatch_schema | REJECT | 1 | False | schema.kind | PASS |
| `rej_wrong_kind_hyphen` | dispatch_schema | REJECT | 1 | False | schema.kind | PASS |
| `rej_top_level_list` | dispatch_schema | REJECT | 1 | False | schema.kind | PASS |
| `rej_empty_object` | dispatch_schema | REJECT | 1 | False | schema.kind | PASS |
| `rej_missing_witness_id` | envelope | REJECT | 1 | False | schema.witness_id | PASS |
| `rej_empty_witness_id` | envelope | REJECT | 1 | False | schema.witness_id | PASS |
| `rej_witness_id_nonstring` | envelope | REJECT | 1 | False | schema.witness_id | PASS |
| `rej_missing_source` | envelope | REJECT | 1 | False | schema.source | PASS |
| `rej_source_empty_object` | envelope | REJECT | 1 | False | schema.source | PASS |
| `rej_source_missing_agent` | envelope | REJECT | 1 | False | schema.source | PASS |
| `rej_source_empty_method` | envelope | REJECT | 1 | False | schema.source | PASS |
| `rej_notes_wrong_type` | envelope | REJECT | 1 | False | schema.notes_type | PASS |
| `rej_claimed_M_mismatch_high` | envelope | REJECT | 1 | False | schema.claimed_M_matches | PASS |
| `rej_claimed_M_mismatch_low` | envelope | REJECT | 1 | False | schema.claimed_M_matches | PASS |
| `rej_claimed_M_zero_with_empty_points` | envelope | REJECT | 1 | False | schema.claimed_M | PASS |
| `rej_claimed_M_negative` | envelope | REJECT | 1 | False | schema.claimed_M | PASS |
| `rej_claimed_M_float` | envelope | REJECT | 1 | False | schema.claimed_M | PASS |
| `rej_claimed_M_bool` | envelope | REJECT | 1 | False | schema.claimed_M | PASS |
| `rej_claimed_M_missing` | envelope | REJECT | 1 | False | schema.claimed_M | PASS |
| `rej_claimed_M_positive_with_empty_points` | envelope | REJECT | 1 | False | schema.claimed_M_matches | PASS |
| `rej_duplicate_exact_d1` | duplicates | REJECT | 1 | False | duplicates_unique, conflict_certificate | PASS |
| `rej_duplicate_equivalent_fractions_d2` | duplicates | REJECT | 1 | False | duplicates_unique, conflict_certificate | PASS |
| `rej_duplicate_int_vs_fraction_string` | duplicates | REJECT | 1 | False | duplicates_unique, conflict_certificate | PASS |
| `rej_duplicate_huge_denominator` | duplicates | REJECT | 1 | False | duplicates_unique, conflict_certificate | PASS |
