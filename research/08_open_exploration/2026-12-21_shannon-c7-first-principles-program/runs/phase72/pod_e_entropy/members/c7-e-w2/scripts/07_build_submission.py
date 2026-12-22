#!/usr/bin/env python3
"""07_build_submission.py -- build concise submission.json from final_summary.json."""
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')


def main():
    with open(os.path.join(OUT, 'final_summary.json')) as f:
        fs = json.load(f)
    with open(os.path.join(OUT, 'final_archive_top.json')) as f:
        arch = json.load(f)
    best = fs['best']
    val = fs.get('validation') or {}
    agg = fs.get('aggregated_counts') or {}
    feas = fs.get('aggregated_feasible_moves') or {}
    sub = {
        'member': 'c7-pod-e/p72-w2',
        'phase': 72,
        'pod': 'pod_e_entropy',
        'role': 'n24 deep multi-start anneal/evolution/order/wide search + independent exact validation',
        'timeline_tree': 'tree-6be26c8968d658d3',
        'status': 'FINAL',
        'timestamp_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'pinned_python': 'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 '
                         '/opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
        'baseline': {
            'construction': 'n18 D2069 oplus K6min (block_diag)',
            'K_rows': best['K'] if fs.get('best_equals_baseline_rows') else fs['baseline'].get('K'),
            'rank': 8, 'pivots': [0, 1, 2, 3, 5, 9, 18, 19],
            'hitting_bad': 0, 'hitting_total': 5764800, 'D': 22759,
            'R_phi': 1.1169961080014525, 'R2': 0.6929631464546269,
            'R_J': 0.5174412455217761, 'R_full': -0.31796343615631706,
            'E_a': 8.130234981800264, 'target': 4.787591356837665,
            'Z': 10.509473441956604, 'C_full': 0.011451575952486526,
            'HminusL': 2.352277082963618,
        },
        'baseline_independent_verification': {
            'script': 'scripts/01_verify_baseline.py',
            'output': 'outputs/01_baseline.json',
            'fast_R_phi': 1.1169961080013726,
            'lib66_R_phi': 1.1169961080013522,
            'fast_minus_lib66_R_phi': 2.042810365310288e-14,
            'fast_R2': 0.6929631464545434,
            'lib66_R2': 0.6929631464545434,
            'D_sizes_equal': [22759, 22759],
            'D_set_equal': True, 'weights_equal': True,
            'hitting_bad_lib66_full_brute': 0,
            'hitting_bad_full_enum_fast': 0,
            'active_cols_natural': [0, 1, 2, 3, 4, 5, 6, 7, 8, 18, 19, 20],
        },
        'best': {
            'K_rows': best['K'],
            'pivots': best['pivots'], 'rank': best['rank'],
            'hitting_bad': best['hit_bad'], 'hitting_total': 5764800,
            'D': best['D'], 'R_phi': best['R_phi'], 'R2': best['R2'],
            'R_J': best['R_J'], 'R_full': best['R_full'],
            'E_a': best['E_a'], 'target': best['target'], 'Z': best['Z'],
            'C_full': best['C_full'], 'HminusL': best['HminusL'],
            'equals_baseline_rows': fs['best_equals_baseline_rows'],
        },
        'below_baseline': fs['below_baseline'],
        'improvement_vs_baseline': fs['improvement_vs_baseline'],
        'R_phi_le_0': fs['R_phi_le_0'],
        'search': {
            'script': 'scripts/03_search_n24.py',
            'seconds_requested': fs['search_wall'],
            'total_worker_seconds': fs['total_worker_seconds'],
            'workers': {k: {'role': v['role'], 'wall': v['wall'], 'complete': v['complete'],
                            'best_R_phi': v['best_R_phi'], 'best_D': v['best_D'],
                            'counts': v['counts']}
                        for k, v in fs['workers'].items()},
            'aggregated_counts': agg,
            'aggregated_feasible_moves': feas,
        },
        'validation': {
            'script': 'scripts/05_validate_candidate.py',
            'output': 'outputs/05_validation.json',
            'checks': val.get('checks'),
            'fast_R_phi': val.get('fast', {}).get('R_phi'),
            'lib66_R_phi': val.get('lib66', {}).get('R_phi'),
            'fast_R2': val.get('fast', {}).get('R2'),
            'lib66_R2': val.get('lib66', {}).get('R2'),
            'D_sizes': val.get('D_sizes'),
            'D_set_equal': val.get('D_set_equal'),
            'weights_equal': val.get('weights_equal'),
            'decimal70_R_phi': (val.get('decimal70') or {}).get('R_phi'),
            'hitting_bad_lib66_vectorized': val.get('hitting_bad_lib66_vectorized'),
            'hitting_bad_full_enum_fast': val.get('hitting_bad_full_enum_fast'),
            'hitting_bad_python_scalar_pivot': val.get('hitting_bad_python_scalar_pivot'),
            'timings_sec': val.get('timings_sec'),
        },
        'corridor': '3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954 (unchanged)',
        'no_global_proof': True,
        'artifacts': {
            'readme': 'README.md',
            'scripts': sorted(os.listdir(os.path.join(ROOT, 'scripts'))),
            'outputs': sorted(os.listdir(OUT)),
            'final_md': 'outputs/final.md',
            'final_summary_json': 'outputs/final_summary.json',
            'archive_top_json': 'outputs/final_archive_top.json',
        },
        'archive_top_R_phi': [r['R_phi'] for r in arch[:10]],
    }
    with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
        json.dump(sub, f, indent=1)
    print('wrote submission.json; below_baseline=%s best_R_phi=%.16f' %
          (sub['below_baseline'], best['R_phi']))


if __name__ == '__main__':
    main()
