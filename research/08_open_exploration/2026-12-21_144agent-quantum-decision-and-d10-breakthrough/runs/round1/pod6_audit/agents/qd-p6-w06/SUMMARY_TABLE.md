| fixture | mode | expect | exit | observed | failed checks (first few) | ok |
|---|---|---|---:|---|---|---|
| pos_decide_plain | plain | accept | 0 | accepted | - | PASS |
| pos_decide_inline_capture | plain | accept | 0 | accepted | - | PASS |
| pos_decide_jsonl_capture | plain | accept | 0 | accepted | - | PASS |
| pos_comments_strings | plain | accept | 0 | accepted | - | PASS |
| pos_benign_identifiers | plain | accept | 0 | accepted | - | PASS |
| pos_namespace | plain | accept | 0 | accepted | - | PASS |
| pos_version_long_string | plain | accept | 0 | accepted | - | PASS |
| pos_version_v_prefix | plain | probe_accept | 0 | accepted | - | PASS |
| pos_import_init_explicit | plain | accept | 0 | accepted | - | PASS |
| pos_import_init_omega_plain | plain | accept | 0 | accepted | - | PASS |
| rerun_pos_decide | rerun | accept | 0 | accepted | - | PASS |
| rerun_pos_classical | rerun | accept | 0 | accepted | - | PASS |
| rerun_pos_omega | rerun | accept | 0 | accepted | - | PASS |
| rerun_pos_benign_identifiers | rerun | accept | 0 | accepted | - | PASS |
| rerun_pos_namespace | rerun | accept | 0 | accepted | - | PASS |
| rerun_pos_no_command | rerun | accept | 0 | accepted | - | PASS |
| rerun_probe_command_false | rerun | probe_accept | 0 | accepted | - | PASS |
| rerun_probe_command_forged_echo | rerun | probe_accept | 0 | accepted | - | PASS |
| token_word__sorry | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__admit | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__sorryAx | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__axiom | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__unsafe | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__partial | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__implemented_by | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__extern | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__csimp | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__native_decide | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__bv_decide | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__ofReduceBool | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__ofReduceNat | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__trustCompiler | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__skipKernelTC | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__by_elab | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__by_elabq | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__run_cmd | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__run_elab | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__run_meta | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__run_tac | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__run_tacq | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__run_io | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__initialize | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__builtin_initialize | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__macro | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__macro_rules | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__syntax | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__elab | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__elab_rules | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__declare_syntax_cat | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__simproc | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__addDecl | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__addDeclCore | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__addAndCompile | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__addAsAxiom | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__addDeclWithoutChecking | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__mkSorry | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__evalExpr | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__evalConst | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__dbg_trace | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__dbgTrace | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__prelude | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__leading_parser | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_word__trailing_parser | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_hash__eval | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_hash__eval_bang | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_hash__exit | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_hash__guard_msgs | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_hash__guard_panic | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| token_hash__info_trees | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| option__debug_skipKernelTC | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| option__compiler_extract_closed | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| option__warn_sorry | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| option__aesop_foo | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| option__trace_profiler_foo | plain | reject | 1 | rejected | file[0].static_no_forbidden_tokens | PASS |
| reject_import_mathlib | plain | reject | 1 | rejected | file[0].static_imports_init_only | PASS |
| reject_import_lean | plain | reject | 1 | rejected | file[0].static_imports_init_only | PASS |
| reject_import_std | plain | reject | 1 | rejected | file[0].static_imports_init_only | PASS |
| reject_import_relative | plain | reject | 1 | rejected | file[0].static_imports_init_only | PASS |
| reject_import_suffix | plain | reject | 1 | rejected | file[0].static_imports_init_only | PASS |
| reject_import_extra_token | plain | reject | 1 | rejected | file[0].static_imports_init_only | PASS |
| probe_public_import | plain | probe_accept | 0 | accepted | - | PASS |
| probe_public_import | rerun | probe_reject | 1 | rejected | replay.file[0].exit_zero, replay.file[0].no_problems, replay.all_declarations_printed, ... (+2) | PASS |
| probe_private_import | plain | probe_accept | 0 | accepted | - | PASS |
| probe_private_import | rerun | probe_reject | 1 | rejected | replay.file[0].exit_zero, replay.file[0].no_problems, replay.all_declarations_printed, ... (+2) | PASS |
| reject_version_4_32_1 | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_version_4_32_20 | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_version_4_32_2_1 | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_version_14_32_2 | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_version_4_32_3 | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_version_number | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_version_missing | plain | reject | 1 | rejected | lean.version_4_32_2 | PASS |
| reject_exit_1 | plain | reject | 1 | rejected | lean.exit_code_zero | PASS |
| reject_exit_bool_false | plain | reject | 1 | rejected | lean.exit_code_zero | PASS |
| reject_exit_string_zero | plain | reject | 1 | rejected | lean.exit_code_zero | PASS |
| reject_exit_negative | plain | reject | 1 | rejected | lean.exit_code_zero | PASS |
| reject_exit_missing | plain | reject | 1 | rejected | lean.exit_code_zero | PASS |
| probe_exit_top_level_fallback | plain | probe_accept | 0 | accepted | - | PASS |
| reject_missing_file | plain | reject | 1 | rejected | file[0].exists, declarations.introduced_by_source.t | PASS |
| reject_hash_mismatch | plain | reject | 1 | rejected | file[0].sha256 | PASS |
| reject_hash_uppercase | plain | reject | 1 | rejected | file[0].sha256 | PASS |
| reject_hash_missing | plain | reject | 1 | rejected | file[0].sha256 | PASS |
| reject_files_empty | plain | reject | 1 | rejected | schema.files_nonempty, declarations.introduced_by_source.t | PASS |
| reject_files_not_list | plain | reject | 1 | rejected | schema.files_nonempty, declarations.introduced_by_source.t | PASS |
| reject_non_utf8_source | plain | reject | 1 | rejected | file[0].utf8, declarations.introduced_by_source.t | PASS |
| probe_source_not_lean_ext | plain | probe_accept | 0 | accepted | - | PASS |
| probe_source_not_lean_ext | rerun | probe_reject | 1 | rejected | replay.file[0].exit_zero, replay.file[0].no_problems, replay.all_declarations_printed, ... (+2) | PASS |
| reject_axiom_sorryAx | plain | reject | 1 | rejected | axioms.allowed.t | PASS |
| reject_axiom_custom | plain | reject | 1 | rejected | axioms.allowed.t | PASS |
| reject_axiom_ofReduceBool | plain | reject | 1 | rejected | axioms.allowed.t | PASS |
| reject_claimed_parsed_mismatch_underclaim | plain | reject | 1 | rejected | axioms.claimed_matches.t | PASS |
| reject_claimed_parsed_mismatch_overclaim | plain | reject | 1 | rejected | axioms.claimed_matches.t | PASS |
| reject_claimed_axioms_nonlist | plain | reject | 1 | rejected | axioms.claimed_matches.t | PASS |
| reject_capture_empty_axiom_list | plain | reject | 1 | rejected | capture.print_axioms_parsed, capture.axiom_diagnostics_clean, axioms.declaration_printed.t | PASS |
| reject_capture_garbage | plain | reject | 1 | rejected | capture.print_axioms_parsed, axioms.declaration_printed.t | PASS |
| reject_capture_wrong_decl_name | plain | reject | 1 | rejected | axioms.declaration_printed.t | PASS |
| reject_capture_jsonl_error | plain | reject | 1 | rejected | capture.axiom_diagnostics_clean | PASS |
| reject_capture_jsonl_sorry_warning | plain | reject | 1 | rejected | capture.axiom_diagnostics_clean | PASS |
| reject_capture_conflicting_duplicates | plain | reject | 1 | rejected | capture.axiom_diagnostics_clean | PASS |
| reject_capture_malformed_dep_list | plain | reject | 1 | rejected | capture.print_axioms_parsed, capture.axiom_diagnostics_clean, axioms.declaration_printed.t | PASS |
| reject_capture_missing_file | plain | reject | 1 | rejected | capture.exists.lean.stdout_path, capture.print_axioms_parsed, axioms.declaration_printed.t | PASS |
| reject_claimed_missing_declaration | plain | reject | 1 | rejected | schema.axioms_covers_declarations | PASS |
| reject_axioms_wrong_type | plain | reject | 1 | rejected | schema.axioms_mapping | PASS |
| reject_axioms_empty_dict | plain | reject | 1 | rejected | schema.axioms_mapping, schema.axioms_covers_declarations | PASS |
| reject_missing_axioms_key | plain | reject | 1 | rejected | schema.axioms_mapping | PASS |
| reject_empty_declarations | plain | reject | 1 | rejected | schema.declarations_nonempty, schema.axioms_mapping | PASS |
| reject_missing_declarations_field | plain | reject | 1 | rejected | schema.declarations_nonempty, schema.axioms_mapping | PASS |
| probe_capture_extra_undeclared_sorryAx | plain | probe_accept | 0 | accepted | - | PASS |
| probe_capture_extra_undeclared_sorryAx | rerun | probe_accept | 0 | accepted | - | PASS |
| probe_claimed_duplicate_axioms | plain | probe_accept | 0 | accepted | - | PASS |
| reject_claim_id_empty | plain | reject | 1 | rejected | schema.claim_id | PASS |
| reject_manifest_kind_unknown | plain | reject | 1 | rejected | schema.kind | PASS |
| reject_declared_not_in_source | plain | reject | 1 | rejected | declarations.introduced_by_source.ghost | PASS |
| reject_declname_unsafe | plain | reject | 1 | rejected | schema.declaration_name_safe.bad name, declarations.introduced_by_source.bad name | PASS |
| probe_unqualified_name_for_namespaced_decl | plain | probe_accept | 0 | accepted | - | PASS |
| probe_unqualified_name_for_namespaced_decl | rerun | probe_reject | 1 | rejected | replay.file[0].exit_zero, replay.file[0].no_problems, replay.all_declarations_printed, ... (+2) | PASS |
| rerun_neg_forged_capture_decide | plain | probe_accept | 0 | accepted | - | PASS |
| rerun_neg_forged_capture_decide | rerun | reject | 1 | rejected | capture.parsed_matches_replay, axioms.claimed_matches.t | PASS |
| rerun_neg_underclaimed_classical | plain | probe_accept | 0 | accepted | - | PASS |
| rerun_neg_underclaimed_classical | rerun | reject | 1 | rejected | capture.parsed_matches_replay, axioms.claimed_matches.t | PASS |
| rerun_neg_compile_error_forged | plain | probe_accept | 0 | accepted | - | PASS |
| rerun_neg_compile_error_forged | rerun | reject | 1 | rejected | replay.file[0].exit_zero, replay.file[0].no_problems, capture.parsed_matches_replay, ... (+2) | PASS |
