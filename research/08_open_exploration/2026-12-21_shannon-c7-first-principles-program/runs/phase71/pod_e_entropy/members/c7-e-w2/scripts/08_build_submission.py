#!/usr/bin/env python3
"""Build submission.json from final_summary.json, validation, baseline and polish."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')


def read(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


fs = read('final_summary.json')
val = read('06_validation.json')
base = read('01_baseline.json')
sub = {
    'phase': 71,
    'worker': 'c7-pod-e/p71-w2',
    'role': 'independent n18 D2069 baseline confirmation; deep multi-role search, order SA, peer lifts; exact validation',
    'status': 'FINAL',
    'write_scope': 'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase71/pod_e_entropy/members/c7-e-w2/',
    'baseline_confirmed': {
        'pin': 'FINAL n18 D2069, rank6, bad 0/117648, R_phi=.8201487036600299',
        'fast': {k: base['fast'][k] for k in ('rank', 'pivots', 'hit_bad', 'D', 'R_phi', 'R2', 'R_J', 'R_full')},
        'lib66': {k: base['lib66'][k] for k in ('rank', 'pivots', 'hit_bad', 'D', 'R_phi', 'R2', 'R_J', 'R_full')},
        'rref_equal': base['rref_equal'],
        'D_set_equal': base['D_set_equal'],
        'weights_equal': base['weights_equal'],
        'fast_minus_lib66': base['fast_minus_lib66'],
        'checks': base['checks'],
    },
    'search': {
        'direct_roles': 'w0 low-T anneal, w1 mid/high-T wide anneal, w2 mixed-seed, w3 evolution/archive, w6 wide-kick bad-count repair + SA; peer polling of sibling phase71 outputs',
        'order_sa': 'w8 and w18 two independent coordinate-order SA workers; exact R_phi-only prefix trie; swaps, double swaps, k-shuffles, insertions, reversals, block moves, scrambles, full permutations',
        'peer_lifter': 'w9 read-only poller of all sibling phase71 member artifacts for n15 rank-5 factors; lifts K15[:,order] (+) line(1,2,3) to n18',
        'roles': fs.get('roles'),
        'totals': fs.get('totals'),
        'improvement_log_lines': fs.get('improvement_log_lines'),
        'polish_summary': fs.get('polish_summary'),
    },
    'best': fs.get('best'),
    'improved_vs_baseline': fs.get('improved_vs_baseline'),
    'improvement_abs': fs.get('improvement_abs'),
    'improvement_relative_pct': fs.get('improvement_relative_pct'),
    'R_phi_le_zero': fs.get('R_phi_le_zero'),
    'validation': {
        'checks': val.get('checks'),
        'fast': val.get('fast'),
        'lib66': val.get('lib66'),
        'fast_minus_lib66': val.get('fast_minus_lib66'),
        'D_set_equal': val.get('D_set_equal'),
        'weights_equal': val.get('weights_equal'),
        'hitting_bad_lib66_vectorized': val.get('hitting_bad_lib66_vectorized'),
        'hitting_bad_python_scalar': val.get('hitting_bad_python_scalar'),
        'hitting_total_nonzero': val.get('hitting_total_nonzero'),
        'decimal70': val.get('decimal70'),
    },
    'honest_scope': [
        'Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954.',
        'No global optimality, no all-n proof, no R_phi<=0 claim unless best.R_phi<=0.',
        'All values are exact finite n18 evaluations; float R_phi/R2 plus independent lib66 and Decimal70.',
    ],
    'files': {
        'readme': 'README.md',
        'baseline_confirmation': 'outputs/01_baseline.json',
        'final_summary': 'outputs/final_summary.json',
        'validation': 'outputs/06_validation.json',
        'best_known': 'outputs/best_known.json',
        'polish': 'outputs/02_polish.json',
        'worker_states': 'outputs/w*_state.json',
        'scripts': ['scripts/01_verify_baseline.py', 'scripts/02_deterministic_polish.py',
                    'scripts/03_search_n18.py', 'scripts/04_order_sa.py', 'scripts/05_lift_peer_n15.py',
                    'scripts/06_validate_candidate.py', 'scripts/07_finalize.py', 'scripts/08_build_submission.py',
                    'scripts/peer_poll.py', 'scripts/n18_lib.py', 'scripts/n15_fast.py'],
    },
}
with open(os.path.join(ROOT, 'submission.json'), 'w') as f:
    json.dump(sub, f, indent=1)
print('wrote submission.json best R_phi', sub['best']['R_phi'], 'improved', sub['improved_vs_baseline'])
