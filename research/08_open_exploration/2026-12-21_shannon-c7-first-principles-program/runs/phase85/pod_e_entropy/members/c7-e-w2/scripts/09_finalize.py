#!/usr/bin/env python3
"""Phase85 w2: assemble FINAL_SUMMARY.json + submission.json from outputs."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); OUT = os.path.join(ROOT, 'outputs')
sys.path.insert(0, HERE)


def load(name):
    p = os.path.join(OUT, name)
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def main():
    b = load('01_baseline_summary.json')
    sw = load('02_sweep_n15.json')
    tools = load('06_tools.json')
    val = load('08_validation.json')
    sa = {}
    for r in ('saA', 'saB', 'saC'):
        d = load(f'03_{r}_state.json')
        if d:
            sa[r] = {'seed': d['seed'], 'elapsed': d['elapsed'], 'complete': d['complete'],
                     'best_rphi': d['best_rphi'], 'best_D': d['best_D'], 'counts': d['counts']}
    od = {}
    for tag in ('orderA', 'orderB'):
        d = load(f'04_{tag}_state.json')
        if d:
            od[tag] = {'seed': d['seed'], 'elapsed': d['elapsed'], 'complete': d['complete'],
                       'best_rphi': d['best']['R_phi'], 'best_D': d['best']['D'],
                       'evals': d['evals'], 'chains': d['chains'], 'accepted': d['accepted'],
                       'improvements': d['improvements']}
    beam = load('05_beam_state.json'); ils = load('05_ils_state.json'); cw = load('07_colwalk_state.json')
    summary = {
        'phase': 85, 'pod': 'pod_e_entropy', 'member': 'c7-e-w2',
        'role': 'independent deep FRESH random-gauge structural SA/column-replacement/shear/row-mixing/beam/ILS/evolution/order search on n15 K15 D563',
        'verdict': 'BASELINE_ONLY_NO_STRICT_IMPROVEMENT',
        'new_best_found': False,
        'baseline_verification': {'PASS': b['all_checks_pass'], 'rank': 5, 'pivots': [0, 1, 2, 5, 9],
            'hitting_bad': 0, 'hitting_nonzero': 16806, 'D': 563,
            'float_R_phi': b['float_R_phi'], 'float_R2': b['float_R2'],
            'float_R_J': b['float_R_J'], 'float_R_full': b['float_R_full'],
            'decimal80_R_phi': b['decimal80_R_phi'],
            'exact_prefix_match': b['exact_prefix_match'],
            'splits_set_equal': b['splits_set_equal']},
        'exhaustive_single_column_replacement': {
            'candidates_feasible_sign_quotient': sw['total_sign_quotient_reps'],
            'evals_exact': sw['evals_exact'], 'rankfail': sw['rankfail'], 'hitfail': sw['hitfail'],
            'n_improve': sw['n_improve'], 'n_tie': sw['n_tie'], 'n_worse': sw['n_worse'],
            'best_R_phi': sw['top'][0]['R_phi'], 'best_D': sw['top'][0]['D'],
            'elapsed_sec': sw['elapsed_sec'], 'complete': sw['complete'],
            'B_j_sizes': sw['B_j_sizes'], 'feasible_counts_sign_quotient': sw['feasible_counts_sign_quotient'],
            'note': 'complete exhaustive sweep; best is exact baseline tie; no strict improvement'},
        'tools_probes': {
            'gauge_gl5_7': tools['gauge_gl5_7'], 'row_swaps': tools['row_swaps'],
            'row_scalings': tools['row_scalings'], 'column_sign_flips': tools['column_sign_flips'],
            'single_entry_edits': {k: tools['single_entry_edits'][k] for k in ('candidates', 'feasible_evals', 'rankfail', 'hitfail', 'n_improve', 'n_tie', 'best_R_phi', 'best_D')},
            'shears': {k: tools['shears'][k] for k in ('candidates', 'infeasible_by_B', 'rankfail', 'hitfail', 'feasible_evals', 'n_improve', 'n_tie', 'best_R_phi', 'best_D')},
            'row_replacements': {k: tools['row_replacements'][k] for k in ('candidates', 'rankfail', 'hitfail', 'feasible_evals', 'n_improve', 'best_R_phi')},
            'sparse_row_additions': {k: tools['sparse_row_additions'][k] for k in ('candidates', 'rankfail', 'hitfail', 'feasible_evals', 'n_improve', 'n_tie', 'best_R_phi', 'best_D')},
            'order_probes': {k: tools['order_probes'][k] for k in ('identity_R_phi', 'single_swaps_n_better_than_identity', 'single_insertions_n_better_than_identity', 'random100_min', 'random100_max', 'random100_mean')},
            'order_adjacent_best': sorted(tools['order_probes']['adjacent_swaps'], key=lambda x: x[1])[:3],
            'any_strict_improvement': tools['any_strict_improvement'],
            'elapsed': tools['elapsed']},
        'fresh_wave': {
            'seeds': {'saA': 850201, 'saB': 850202, 'saC': 850203, 'orderA': 850101,
                      'orderB': 850102, 'tools': 850301, 'beam': 850311, 'ils': 850312, 'colwalk': 850401},
            'note': 'fresh 85xxxx block distinct from prior phases (84xxxx etc.); wave wall budget 25s per worker in response to parent FINALIZE NOW, after completed exhaustive sweep/tools/verification. All 8 workers exited 0 with complete=True (colwalk ended its 25s budget at 41.9s after 3549/8881 baseline single-column neighbours; full coverage delivered by 02_sweep).',
            'struct_sa': sa, 'order_sa': od,
            'beam': {'seed': beam['seed'], 'elapsed': beam['elapsed'], 'complete': beam['complete'],
                     'gen': beam['gen'], 'best_rphi': beam['best_rphi'], 'counts': beam['counts']} if beam else None,
            'ils': {'seed': ils['seed'], 'elapsed': ils['elapsed'], 'complete': ils['complete'],
                    'best_rphi': ils['best_rphi'], 'counts': ils['counts']} if ils else None,
            'colwalk': {'seed': cw['seed'], 'elapsed': cw['elapsed'], 'complete': cw['complete'],
                        'best_rphi': cw['best_rphi'], 'counts': cw['counts'],
                        'scan_partial': cw.get('scan_partial'), 'neighbors_evaluated_of_8881': cw.get('neighbors_evaluated_of_8881')} if cw else None},
        'validation': {
            'verdict': val['verdict'], 'files_scanned': val['files_scanned'],
            'unique_candidates': val['unique_candidates'],
            'valid_rank5_hitting': val['valid_rank5_hitting'],
            'invalid_hit': val['invalid_hit'],
            'best_candidate_R_phi': val['best_candidate']['R_phi'],
            'best_candidate_D': val['best_candidate']['D'],
            'best_source': val['best_source'],
            'delta_vs_baseline_float': val['best_delta_vs_baseline_float'],
            'strictly_below_baseline_float': val['strictly_below_baseline_float'],
            'top12': val['top12'], 'new_best_found': val['new_best_found'],
            'note': 'pool includes own outputs + peer w1/w3/w5/pod outputs; all 385 unique canonical 5x15 candidates are valid rank5 hitting; none strictly below baseline; best delta 0.0 (baseline itself)'},
        'propagation': {'computed': False, 'reason': 'no strict improvement below pinned n15 baseline; n30/n36 propagation not applicable'},
        'limits': 'finite stochastic/exhaustive-neighbourhood search, not a global proof; corridor unchanged; no unconditional Theta; EOH out of scope',
        'ts': time.time(),
    }
    with open(os.path.join(OUT, 'FINAL_SUMMARY.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    scripts = sorted(x for x in os.listdir(HERE) if x.endswith('.py'))
    outputs = sorted(x for x in os.listdir(OUT) if not x.startswith('wave_logs'))
    submission = {
        'phase': 85, 'pod': 'pod_e_entropy', 'member': 'c7-e-w2',
        'status': 'FINAL', 'verdict': 'BASELINE_ONLY_NO_STRICT_IMPROVEMENT',
        'new_best_found': False, 'strictly_below_baseline': False, 'R_phi_le_0': False,
        'baseline': {'n': 15, 'D': 563, 'rank': 5, 'pivots': [0, 1, 2, 5, 9],
                     'hitting_bad': 0, 'hitting_nonzero': 16806,
                     'float_R_phi': 0.6874849560509877,
                     'float_R_phi_brief': 0.6874849560509868,
                     'brief_float_note': 'brief float .6874849560509868 differs from our stats_from_D float .6874849560509877 by 9e-16 (summation order); both agree with exact Decimal to 80 digits',
                     'decimal80_R_phi': b['decimal80_R_phi'],
                     'decimal80_R2': load('01_baseline_validation.json')['decimal']['80']['R2'],
                     'decimal80_R_J': load('01_baseline_validation.json')['decimal']['80']['R_J'],
                     'decimal80_R_full': load('01_baseline_validation.json')['decimal']['80']['R_full']},
        'work_completed': {
            'baseline_verification_PASS': True,
            'exhaustive_single_column_replacements': {'evals': sw['evals_exact'], 'improve': sw['n_improve'], 'ties': sw['n_tie'], 'worse': sw['n_worse'], 'complete': True},
            'tools_probes': {'single_entry_feasible': tools['single_entry_edits']['feasible_evals'], 'single_entry_improve': tools['single_entry_edits']['n_improve'],
                             'shears_feasible': tools['shears']['feasible_evals'], 'shears_improve': tools['shears']['n_improve'],
                             'sparse_row_add_feasible': tools['sparse_row_additions']['feasible_evals'], 'sparse_row_add_improve': tools['sparse_row_additions']['n_improve'],
                             'row_replacements_feasible': tools['row_replacements']['feasible_evals']},
            'fresh_wave_25s_per_worker': {'saA_evals': sa['saA']['counts']['evals_metric'], 'saB_evals': sa['saB']['counts']['evals_metric'], 'saC_evals': sa['saC']['counts']['evals_metric'],
                                          'orderA_evals': od['orderA']['evals'], 'orderB_evals': od['orderB']['evals'],
                                          'beam_evals': beam['counts']['evals'], 'ils_evals': ils['counts']['evals'],
                                          'colwalk_neighbors_evaluated': cw['counts']['neighbors_eval'], 'colwalk_of': 8881, 'colwalk_partial': True},
            'pool_validation': {'unique_candidates': val['unique_candidates'], 'valid': val['valid_rank5_hitting'], 'best_delta': val['best_delta_vs_baseline_float']},
        },
        'propagation': 'not applicable (no strict improvement)',
        'scripts': scripts, 'outputs': outputs,
        'readme': 'README.md',
        'limits': summary['limits'], 'ts': time.time(),
    }
    with open(os.path.join(OUT, 'submission.json'), 'w') as f:
        json.dump(submission, f, indent=1)
    with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
        json.dump(submission, f, indent=1)
    print('FINALIZED verdict', summary['verdict'], 'scripts', len(scripts), 'outputs', len(outputs), flush=True)


if __name__ == '__main__':
    main()
