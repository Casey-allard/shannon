#!/usr/bin/env python3
"""Aggregate ESH level k=3,4,5 results on C5, C7, C7^2.

Uses cached Aut-orbit reps in outputs/ and the probe JSONs for C7^2 if present;
recomputes C5 and C7 directly.  Saves outputs/01_esh_results.json.
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from eshlib import solve_esh, theta_invariant


def main():
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    res = {'theta_C7': theta, 'theta_C7sq': theta ** 2, 'results': {}}
    for p, d, name in [(5, 1, 'C5'), (7, 1, 'C7')]:
        th, st, zv = theta_invariant(p, d)
        rec = {'theta': th, 'theta_status': st, 'levels': {}}
        for k in [3, 4, 5]:
            t = time.time()
            r = solve_esh(p, d, [k], solver='CLARABEL', cache_dir=OUT, verbose=False)
            r['wall_seconds'] = round(time.time() - t, 3)
            rec['levels'][str(k)] = r
            print(name, 'k', k, 'value', r['value'], 'status', r['status'],
                  'ineq', r['n_inequalities'], flush=True)
        res['results'][name] = rec
    # C7^2: use saved probe JSONs (k3,k4,k5) if available, otherwise compute
    rec = {'theta': None, 'theta_status': None, 'levels': {}}
    th, st, zv = theta_invariant(7, 2)
    rec['theta'] = th
    rec['theta_status'] = st
    for k in [3, 4, 5]:
        path = os.path.join(OUT, f'probe_esh_c7sq_k{k}.json')
        if os.path.exists(path):
            with open(path) as f:
                r = json.load(f)
        else:
            r = dict(value=None, status='not_completed_in_phase2_timebox',
                     note='ESH k=5 C7^2 run stopped during hull-cache processing per lead wrap-up; k=3,k=4 completed')
        rec['levels'][str(k)] = r
        print('C7sq', 'k', k, 'value', r.get('value'), 'status', r.get('status'),
              'ineq', r.get('n_inequalities'), flush=True)
    res['results']['C7sq'] = rec
    # calibration comparisons
    res['alpha_exact'] = {'C5': 2, 'C7': 3, 'C7sq': 10}
    res['rho2_reference'] = {'C7': 3, 'C7sq_bracket': [10.006281876191439, 10.014761948714701]}
    # monotonicity across levels
    mono = {}
    for name in ['C5', 'C7', 'C7sq']:
        vals = [res['results'][name]['levels'][str(k)].get('value') for k in [3, 4, 5]]
        mono[name] = vals
    res['level_values_345'] = mono
    with open(os.path.join(OUT, '01_esh_results.json'), 'w') as f:
        json.dump(res, f, indent=2)
    print('wrote', os.path.join(OUT, '01_esh_results.json'))


if __name__ == '__main__':
    main()
