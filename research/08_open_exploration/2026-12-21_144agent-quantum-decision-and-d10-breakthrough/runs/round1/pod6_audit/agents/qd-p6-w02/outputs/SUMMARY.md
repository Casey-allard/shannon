# qd-p6-w02 discrete_z7 adversarial fixture results

- Suite: `qd-p6-w02-discrete-z7-adversarial-fixtures-v1`
- Pinned verifier: `checks/verify_lower_and_quantum.py` sha256 `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`
- Verifier `--selftest`: ok=True 64/64 matched
- Fixtures: 16 positive (accept) + 99 negative (reject) = 115; matched 115/115
- Multi-witness invocation tests: 2/2 matched
- Every fixture executed twice; byte-identical runs: 115/115 (invocation tests 2/2)
- Overall: PASS (assertions failed: 0)

| # | fixture | category | expected | exit | failed_checks | failed detail (exact; parse-error detail truncated) |
|---:|---|---|---|---:|---|---|
| 1 | `pos_d1_M1_single_zero` | positive | accept | 0 | — | — |
| 2 | `pos_d1_M2_exact_gap2` | positive | accept | 0 | — | — |
| 3 | `pos_d1_M3_wrap` | positive | accept | 0 | — | — |
| 4 | `pos_d2_M1_single_nonzero` | positive | accept | 0 | — | — |
| 5 | `pos_d2_M2_exact_distance2` | positive | accept | 0 | — | — |
| 6 | `pos_d2_M2_one_coord_near_other_far` | positive | accept | 0 | — | — |
| 7 | `pos_d2_M6_two_rows` | positive | accept | 0 | — | — |
| 8 | `pos_d2_M9_product_024` | positive | accept | 0 | — | — |
| 9 | `pos_d3_M3_diagonal_wrap` | positive | accept | 0 | — | — |
| 10 | `pos_d3_M27_product_024` | positive | accept | 0 | — | — |
| 11 | `pos_d4_M81_product_024` | positive | accept | 0 | — | — |
| 12 | `pos_d5_M243_product_024` | positive | accept | 0 | — | — |
| 13 | `pos_d11_M3_alt_bigint_path` | positive | accept | 0 | — | — |
| 14 | `pos_d16_M2_upper_d_boundary` | positive | accept | 0 | — | — |
| 15 | `pos_notes_string` | positive | accept | 0 | — | — |
| 16 | `pos_extra_unknown_fields` | positive | accept | 0 | — | — |
| 17 | `neg_duplicate_adjacent_pair_d1` | duplicate_point | reject | 1 | `duplicates_unique`<br>`conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `duplicates_unique`: `unique=1 len=2`<br>`conflict_bigint_bitmask`: `{"pair": [0, 1]}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 18 | `neg_duplicate_nonadjacent_d2` | duplicate_point | reject | 1 | `duplicates_unique`<br>`conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `duplicates_unique`: `unique=2 len=3`<br>`conflict_bigint_bitmask`: `{"pair": [0, 2]}`<br>`conflict_direct_cyclic`: `{"pair": [0, 2]}` |
| 19 | `neg_duplicate_all_same_d2` | duplicate_point | reject | 1 | `duplicates_unique`<br>`conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `duplicates_unique`: `unique=1 len=3`<br>`conflict_bigint_bitmask`: `{"pair": [0, 1]}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 20 | `neg_claimed_M_too_high` | claimed_M | reject | 1 | `schema.claimed_M_matches` | `schema.claimed_M_matches`: `claimed_M=4 len(points)=3` |
| 21 | `neg_claimed_M_too_low` | claimed_M | reject | 1 | `schema.claimed_M_matches` | `schema.claimed_M_matches`: `claimed_M=2 len(points)=3` |
| 22 | `neg_claimed_M_zero` | claimed_M | reject | 1 | `schema.claimed_M`<br>`schema.claimed_M_matches` | `schema.claimed_M`: `0`<br>`schema.claimed_M_matches`: `claimed_M=0 len(points)=1` |
| 23 | `neg_claimed_M_float` | claimed_M | reject | 1 | `schema.claimed_M` | `schema.claimed_M`: `1.0` |
| 24 | `neg_claimed_M_bool_true` | claimed_M | reject | 1 | `schema.claimed_M` | `schema.claimed_M`: `true` |
| 25 | `neg_claimed_M_string` | claimed_M | reject | 1 | `schema.claimed_M` | `schema.claimed_M`: `1` |
| 26 | `neg_claimed_M_negative` | claimed_M | reject | 1 | `schema.claimed_M`<br>`schema.claimed_M_matches` | `schema.claimed_M`: `-1`<br>`schema.claimed_M_matches`: `claimed_M=-1 len(points)=1` |
| 27 | `neg_claimed_M_null` | claimed_M | reject | 1 | `schema.claimed_M` | `schema.claimed_M`: `null` |
| 28 | `neg_claimed_M_huge` | claimed_M | reject | 1 | `schema.claimed_M_matches` | `schema.claimed_M_matches`: `claimed_M=100000000000000000000 len(points)=1` |
| 29 | `neg_out_of_range_7_d2` | out_of_range | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 coordinate 7 outside [0,6]"]` |
| 30 | `neg_out_of_range_negative_d1` | out_of_range | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 coordinate -1 outside [0,6]"]` |
| 31 | `neg_out_of_range_huge_d1` | out_of_range | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 coordinate 100000000000000000000 outside [0,6]"]` |
| 32 | `neg_out_of_range_late_point_d3` | out_of_range | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 2 coordinate 7 outside [0,6]"]` |
| 33 | `neg_coord_float_zero` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate 0.0"]` |
| 34 | `neg_coord_float_half` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate 0.5"]` |
| 35 | `neg_coord_float_exp_integral` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate 2.0"]` |
| 36 | `neg_coord_string` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate '0'"]` |
| 37 | `neg_coord_bool_true` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate True"]` |
| 38 | `neg_coord_bool_false` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate False"]` |
| 39 | `neg_coord_null` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate None"]` |
| 40 | `neg_coord_list` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate [0]"]` |
| 41 | `neg_coord_object` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has non-integer coordinate {'x': 0}"]` |
| 42 | `neg_coord_string_late_d2` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 has non-integer coordinate '0'"]` |
| 43 | `neg_coord_float_late_d2` | non_integer_coord | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 has non-integer coordinate 2.0"]` |
| 44 | `neg_conflict_adjacent_d2` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 45 | `neg_conflict_cyclic_wrap_d1` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 46 | `neg_conflict_diagonal_unit` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 47 | `neg_conflict_late_pair` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [1, 2]}` |
| 48 | `neg_conflict_wrap_coord0_d2` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 49 | `neg_conflict_self_wrap_both_d2` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [0, 1]}` |
| 50 | `neg_conflict_M4_middle_pair_d3` | conflict | reject | 1 | `conflict_bigint_bitmask`<br>`conflict_direct_cyclic` | `conflict_bigint_bitmask`: `{"pair": null}`<br>`conflict_direct_cyclic`: `{"pair": [2, 3]}` |
| 51 | `neg_missing_witness_id` | missing_field | reject | 1 | `schema.witness_id` | `schema.witness_id`: `null` |
| 52 | `neg_missing_kind` | missing_field | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 53 | `neg_missing_d` | missing_field | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `null`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 54 | `neg_missing_claimed_M` | missing_field | reject | 1 | `schema.claimed_M` | `schema.claimed_M`: `null` |
| 55 | `neg_missing_points` | missing_field | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["points must be a list"]` |
| 56 | `neg_missing_source` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 57 | `neg_source_missing_pod` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 58 | `neg_source_missing_agent` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 59 | `neg_source_missing_method` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 60 | `neg_source_empty_method` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 61 | `neg_source_whitespace_pod` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 62 | `neg_source_wrong_type_string` | missing_field | reject | 1 | `schema.source` | `schema.source`: `source.pod, source.agent and source.method must be non-empty strings` |
| 63 | `neg_notes_wrong_type_list` | missing_field | reject | 1 | `schema.notes_type` | `schema.notes_type`: `list` |
| 64 | `neg_notes_wrong_type_int` | missing_field | reject | 1 | `schema.notes_type` | `schema.notes_type`: `int` |
| 65 | `neg_empty_object` | missing_field | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 66 | `neg_json_empty_file` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Expecting value: line 1 column 1 (char 0)` |
| 67 | `neg_json_truncated` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Expecting ',' delimiter: line 1 column 106 (char 105)` |
| 68 | `neg_json_trailing_comma_object` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Illegal trailing comma before end of object: line 1 column 215 (char 214)` |
| 69 | `neg_json_trailing_comma_array` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Illegal trailing comma before end of array: line 1 column 116 (char 115)` |
| 70 | `neg_json_single_quotes` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Expecting property name enclosed in double quotes: line 1 column 2 (char 1)` |
| 71 | `neg_json_trailing_data` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Extra data: line 2 column 1 (char 208)` |
| 72 | `neg_json_comment` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Expecting value: line 1 column 1 (char 0)` |
| 73 | `neg_json_unquoted_key` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Expecting property name enclosed in double quotes: line 1 column 2 (char 1)` |
| 74 | `neg_json_utf8_bom` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid JSON: Unexpected UTF-8 BOM (decode using utf-8-sig): line 1 column 1 (char 0)` |
| 75 | `neg_json_invalid_utf8` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `invalid UTF-8: 'utf-8' codec can't decode byte 0xff in position 16: invalid start byte` |
| 76 | `neg_json_nan_coordinate` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON constant rejected: NaN` |
| 77 | `neg_json_infinity_coordinate` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON constant rejected: Infinity` |
| 78 | `neg_json_negative_infinity_coordinate` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON constant rejected: -Infinity` |
| 79 | `neg_json_overflow_positive_1e999` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON number rejected: 1e999` |
| 80 | `neg_json_overflow_negative_1e999` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON number rejected: -1e999` |
| 81 | `neg_json_nan_claimed_M` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON constant rejected: NaN` |
| 82 | `neg_json_infinity_in_source` | malformed_json | reject | 1 | `json.strict_parse` | `json.strict_parse`: `non-finite JSON constant rejected: Infinity` |
| 83 | `neg_dup_key_top_level_d` | duplicate_key | reject | 1 | `json.strict_parse` | `json.strict_parse`: `duplicate JSON object key: 'd'` |
| 84 | `neg_dup_key_top_level_points` | duplicate_key | reject | 1 | `json.strict_parse` | `json.strict_parse`: `duplicate JSON object key: 'points'` |
| 85 | `neg_dup_key_nested_source_pod` | duplicate_key | reject | 1 | `json.strict_parse` | `json.strict_parse`: `duplicate JSON object key: 'pod'` |
| 86 | `neg_dup_key_identical_value` | duplicate_key | reject | 1 | `json.strict_parse` | `json.strict_parse`: `duplicate JSON object key: 'witness_id'` |
| 87 | `neg_dup_key_unicode_escape` | duplicate_key | reject | 1 | `json.strict_parse` | `json.strict_parse`: `duplicate JSON object key: 'witness_id'` |
| 88 | `neg_dup_key_nested_unknown_object` | duplicate_key | reject | 1 | `json.strict_parse` | `json.strict_parse`: `duplicate JSON object key: 'a'` |
| 89 | `neg_top_level_json_array_empty` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 90 | `neg_top_level_json_string` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 91 | `neg_top_level_json_null` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 92 | `neg_top_level_json_number` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 93 | `neg_wrong_kind_typo` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind 'discrete_z7_bad'` |
| 94 | `neg_wrong_kind_uppercase` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind 'DISCRETE_Z7'` |
| 95 | `neg_wrong_kind_trailing_space` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind 'discrete_z7 '` |
| 96 | `neg_wrong_kind_integer` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind 7` |
| 97 | `neg_wrong_kind_null` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind None` |
| 98 | `neg_manifest_kind_override_to_bad` | wrong_kind | reject | 1 | `schema.kind` | `schema.kind`: `unrecognized kind 'discrete_z7_bad'` |
| 99 | `neg_empty_points_claimed_M0` | empty_or_degenerate | reject | 1 | `schema.claimed_M` | `schema.claimed_M`: `0` |
| 100 | `neg_empty_points_claimed_M1` | empty_or_degenerate | reject | 1 | `schema.claimed_M_matches` | `schema.claimed_M_matches`: `claimed_M=1 len(points)=0` |
| 101 | `neg_empty_points_claimed_M5_d3` | empty_or_degenerate | reject | 1 | `schema.claimed_M_matches` | `schema.claimed_M_matches`: `claimed_M=5 len(points)=0` |
| 102 | `neg_points_object_not_list` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["points must be a list"]` |
| 103 | `neg_points_null_not_list` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["points must be a list"]` |
| 104 | `neg_point_not_list_string` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 is not a list"]` |
| 105 | `neg_point_not_list_object` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 is not a list"]` |
| 106 | `neg_point_length_short` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 has length 1 != d=2"]` |
| 107 | `neg_point_length_long` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 1 has length 2 != d=1"]` |
| 108 | `neg_point_empty_list` | empty_or_degenerate | reject | 1 | `schema.points_integer_range` | `schema.points_integer_range`: `["point 0 has length 0 != d=2"]` |
| 109 | `neg_d_zero` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `0`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 110 | `neg_d_17` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `17`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 111 | `neg_d_negative` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `-1`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 112 | `neg_d_float` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `2.0`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 113 | `neg_d_bool_true` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `true`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 114 | `neg_d_string` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `2`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |
| 115 | `neg_d_null` | empty_or_degenerate | reject | 1 | `schema.d`<br>`schema.points_integer_range` | `schema.d`: `null`<br>`schema.points_integer_range`: `["d must be an integer in 1..16"]` |

## Multi-witness invocation tests

- `duplicate_witness_id_pair`: exit 1, matched=True, deterministic=True, report `outputs/invocation_duplicate_witness_id_pair.stdout.json`
- `mixed_positive_negative_pair`: exit 1, matched=True, deterministic=True, report `outputs/invocation_mixed_positive_negative_pair.stdout.json`

Full exact per-fixture outputs are in `outputs/<fixture>.stdout.json` (byte-exact stdout of the pinned verifier) and `outputs/<fixture>.stderr.txt` (empty for all fixtures). `outputs/results.json` holds every expectation, actual failed check/detail, sha256, and assertion outcome.
