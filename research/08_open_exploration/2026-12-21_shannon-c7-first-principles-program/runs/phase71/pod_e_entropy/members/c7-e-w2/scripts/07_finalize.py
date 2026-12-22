#!/usr/bin/env python3
"""07_finalize.py -- aggregate Phase71 w2 worker states and write concise results."""
import glob
import importlib.util
import json
import os
import sys
import time
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
if HERE not in sys.path:
    sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

BASELINE_RPHI = 0.8201487036600299


def compact(rec):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec.get('rank', 6)), 'hit_bad': int(rec.get('hit_bad', 0)),
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
    }


def read_json(path):
    with open(path) as f:
        return json.load(f)


def main():
    bk0 = read_json(os.path.join(OUT, 'baseline_best_known.json'))
    base = lib.evaluate(np.array(bk0['K'], dtype=np.int64))
    assert base is not None
    baseline = compact(base)

    states = {}
    candidates = []
    for p in sorted(glob.glob(os.path.join(OUT, 'w*_state.json'))):
        name = os.path.basename(p)
        try:
            d = read_json(p)
        except Exception:
            continue
        states[name] = d
        for key in ('best', 'best_n18'):
            rec = d.get(key)
            if not isinstance(rec, dict):
                continue
            K = rec.get('K')
            if (isinstance(K, list) and len(K) == 6 and len(K[0]) == 18
                    and 'R_phi' in rec):
                candidates.append((float(rec['R_phi']), name, key, rec))
    # Also include the published best_known and polish result.
    if os.path.exists(os.path.join(OUT, 'best_known.json')):
        try:
            rec = read_json(os.path.join(OUT, 'best_known.json'))
            candidates.append((float(rec['R_phi']), 'best_known.json', 'best', rec))
        except Exception:
            pass
    assert candidates
    candidates.sort(key=lambda x: x[0])
    # Re-evaluate the winner exactly with the fast exact evaluator.
    raw = candidates[0][3]
    rec = lib.evaluate(np.array(raw['K'], dtype=np.int64), use_cache=False)
    assert rec is not None
    final = compact(rec)
    # Sanity vs the candidate's recorded value.
    final['state_reported_R_phi'] = float(raw['R_phi'])
    final['recompute_minus_reported'] = float(final['R_phi'] - raw['R_phi'])
    assert abs(final['R_phi'] - float(raw['R_phi'])) < 5e-11

    # If an even lower best_known existed, ensure it won (evaluate handles canonicalization).
    tmp = os.path.join(OUT, 'best_known.json.tmp.finalize')
    with open(tmp, 'w') as f:
        json.dump(final, f, indent=1)
    os.replace(tmp, os.path.join(OUT, 'best_known.json'))

    # Role summaries.
    roles = {}
    totals = Counter()
    for name, d in sorted(states.items()):
        counts = d.get('counts') or {}
        role = d.get('role', name)
        cnum = {}
        for k, v in counts.items():
            if isinstance(v, (int, float)) and k != 'selftest_max_abs_diff':
                totals[k] += v
                cnum[k] = v
        roles[name] = {
            'role': role, 'wall_s': d.get('wall'), 'complete': d.get('complete'),
            'chains': d.get('chains'),
            'best_R_phi': (d.get('best') or {}).get('R_phi') if isinstance(d.get('best'), dict) else None,
            'best_D': (d.get('best') or {}).get('D') if isinstance(d.get('best'), dict) else None,
            'counts': cnum,
        }

    # Parse improvement lines from all worker logs (chronological by file name, not wall).
    improvements = []
    for p in sorted(glob.glob(os.path.join(OUT, 'w*.log'))):
        name = os.path.basename(p)
        try:
            with open(p) as f:
                for line in f:
                    if 'IMPROVED' in line or 'FILE BEST accepted' in line or 'LIFT IMPROVED' in line:
                        improvements.append({'log': name, 'line': line.strip()})
        except Exception:
            pass

    polish = None
    pp = os.path.join(OUT, '02_polish.json')
    if os.path.exists(pp):
        polish = read_json(pp)
    validation = None
    vp = os.path.join(OUT, '06_validation.json')
    if os.path.exists(vp):
        validation = read_json(vp)

    final_summary = {
        'phase': 71, 'member': 'c7-pod-e/p71-w2', 'task': 'n18 rank-6 deep multi-start search/order SA/peer lifts + independent validation',
        'baseline': {
            'R_phi': baseline['R_phi'], 'D': baseline['D'], 'R2': baseline['R2'],
            'R_J': baseline['R_J'], 'R_full': baseline['R_full'],
            'E_a': baseline['E_a'], 'target': baseline['target'],
            'rank': 6, 'hit_bad': 0, 'hit_total': 117648,
        },
        'best': final,
        'improved_vs_baseline': bool(final['R_phi'] < BASELINE_RPHI - 1e-12),
        'improvement_abs': float(BASELINE_RPHI - final['R_phi']),
        'improvement_relative_pct': float(100.0 * (BASELINE_RPHI - final['R_phi']) / BASELINE_RPHI),
        'R_phi_le_zero': bool(final['R_phi'] <= 0.0),
        'best_candidate_sources': [{'R_phi': r[0], 'state': r[1], 'key': r[2]} for r in candidates[:10]],
        'roles': roles,
        'totals': dict(totals),
        'improvement_log_lines': improvements,
        'polish_summary': None if polish is None else {
            'input_R_phi': polish.get('input_R_phi'),
            'final_R_phi': polish.get('final_R_phi'),
            'improved': polish.get('improved'),
            'wall_s': polish.get('wall_s'),
        },
        'validation_summary': None if validation is None else {
            'checks': validation.get('checks'),
            'fast_R_phi': (validation.get('fast') or {}).get('R_phi'),
            'fast_R2': (validation.get('fast') or {}).get('R2'),
            'lib66_R_phi': (validation.get('lib66') or {}).get('R_phi'),
            'lib66_R2': (validation.get('lib66') or {}).get('R2'),
            'decimal70_R_phi': (validation.get('decimal70') or {}).get('R_phi'),
            'D_sizes': validation.get('D_sizes'),
            'hitting_total_nonzero': validation.get('hitting_total_nonzero'),
        },
        'wall_end': time.time(),
    }
    with open(os.path.join(OUT, 'final_summary.json'), 'w') as f:
        json.dump(final_summary, f, indent=1)
    print('FINAL best R_phi %.15f D=%d rank=%d bad=%d improved=%s abs=%.12g rel=%.6f%%' %
          (final['R_phi'], final['D'], final['rank'], final['hit_bad'],
           final_summary['improved_vs_baseline'], final_summary['improvement_abs'],
           final_summary['improvement_relative_pct']))
    print('TOTALS', dict(totals))
    for name, r in roles.items():
        print(name, 'best', r['best_R_phi'], 'D', r['best_D'], 'chains', r['chains'],
              'wall', r['wall_s'], 'counts', r['counts'])


if __name__ == '__main__':
    main()
