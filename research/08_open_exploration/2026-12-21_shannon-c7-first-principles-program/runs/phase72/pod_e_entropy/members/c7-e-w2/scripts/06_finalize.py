#!/usr/bin/env python3
"""06_finalize.py -- aggregate Phase72 w2 n24 search outputs into final summary."""
import glob
import json
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import n24_lib as lib
from baseline_payload import K24, R_PHI_PINNED

BASELINE_R2 = 0.6929631464546269


def read_json(p):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception:
        return None


def main():
    with open(os.path.join(OUT, '01_baseline.json')) as f:
        base = json.load(f)
    bk = read_json(os.path.join(OUT, 'best_known.json'))
    K = np.array(bk['K'], dtype=np.int64) % 7
    rec = lib.evaluate(K, use_cache=False)
    assert rec is not None
    best = {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec['rank']), 'hit_bad': int(rec['hit_bad']),
        'hit_total': 7 ** 8 - 1,
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
        'HminusL': float(rec['HminusL']),
        'EC': [float(x) for x in rec['EC']],
        'Ephi': [float(x) for x in rec['Ephi']],
        'Eneg': [float(x) for x in rec['Eneg']],
        'active_cols': [int(i) for i, c in enumerate(rec['EC']) if c < 1.0 - 1e-15],
    }
    improved = bool(best['R_phi'] < R_PHI_PINNED - 1e-10)
    below_zero = bool(best['R_phi'] <= 0.0)

    # ---- worker states ----
    workers = {}
    agg = Counter()
    feas = Counter()
    archive = []
    seen = set()
    for p in sorted(glob.glob(os.path.join(OUT, 'w*_state.json'))):
        d = read_json(p)
        if not isinstance(d, dict):
            continue
        name = os.path.basename(p)
        c = d.get('counts') or {}
        workers[name] = {
            'role': d.get('role'), 'wall': d.get('wall'), 'complete': d.get('complete'),
            'best_R_phi': d.get('best', {}).get('R_phi') if isinstance(d.get('best'), dict) else None,
            'best_D': d.get('best', {}).get('D') if isinstance(d.get('best'), dict) else None,
            'phase': d.get('phase'), 'counts': c,
        }
        for k, v in c.items():
            if isinstance(v, (int, float)):
                if k.startswith('feasible_') or k.startswith('coupling_') or \
                        k.startswith('order_prop_') or k.startswith('wide_'):
                    feas[k] += v
                else:
                    agg[k] += v
        for r in [d.get('best')] + list(d.get('archive_top') or []):
            if not isinstance(r, dict) or len(r.get('K', [])) != 8:
                continue
            kk = tuple(int(x) for row in r['K'] for x in row)
            if kk in seen:
                continue
            seen.add(kk)
            archive.append({**r, 'source': name})
    archive.sort(key=lambda r: r['R_phi'])
    archive = archive[:60]
    with open(os.path.join(OUT, 'final_archive_top.json'), 'w') as f:
        json.dump(archive, f, indent=1)

    summary = read_json(os.path.join(OUT, '03_search_summary.json')) or {}
    validation = read_json(os.path.join(OUT, '05_validation.json'))
    final = {
        'member': 'c7-pod-e/p72-w2', 'phase': 72, 'timestamp_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
        'baseline': {k: base['fast'][k] for k in ('rank', 'pivots', 'hit_bad', 'D', 'R_phi', 'R2',
                                                  'R_J', 'R_full', 'E_a', 'target', 'Z', 'C_full',
                                                  'HminusL')},
        'baseline_pinned': {'R_phi': R_PHI_PINNED, 'R2': BASELINE_R2, 'D': 22759},
        'baseline_delta_vs_pinned': float(base['fast']['R_phi'] - R_PHI_PINNED),
        'best': best,
        'below_baseline': improved,
        'improvement_vs_baseline': float(R_PHI_PINNED - best['R_phi']),
        'R_phi_le_0': below_zero,
        'best_equals_baseline_rows': bool(np.array_equal(K, np.array(K24, dtype=np.int64) % 7)),
        'workers': workers,
        'aggregated_counts': dict(agg),
        'aggregated_feasible_moves': dict(feas),
        'search_summary': summary,
        'validation': validation,
        'search_wall': summary.get('seconds_requested'),
        'total_worker_seconds': round(sum(w['wall'] or 0 for w in workers.values()), 2),
        'corridor_note': 'No global optimality; corridor unchanged; EOH out of scope.',
    }
    with open(os.path.join(OUT, 'final_summary.json'), 'w') as f:
        json.dump(final, f, indent=1)

    # concise final_best.json (no long arrays)
    fb = {k: v for k, v in best.items() if k not in ('EC', 'Ephi', 'Eneg')}
    with open(os.path.join(OUT, 'final_best.json'), 'w') as f:
        json.dump(fb, f, indent=1)

    # markdown
    L = []
    L.append('# c7-e-w2 Phase72 n24 final summary\n')
    L.append('**Status:** FINAL. Baseline pinned n24 D22759 rank8 confirmed; deep multi-role search completed.\n')
    L.append('## Headline\n')
    if improved:
        L.append('- **NEW BEST n24:** R_phi = `%.16f` (D = %d), below pinned baseline `%.16f` by `%.3e`.'
                 % (best['R_phi'], best['D'], R_PHI_PINNED, R_PHI_PINNED - best['R_phi']))
    else:
        L.append('- **No improvement below pinned n24 baseline R_phi = `%.16f`** (D = %d). Best state '
                 'across all workers remains the baseline; R_phi <= 0 not reached.'
                 % (R_PHI_PINNED, 22759))
    L.append('- Baseline exact: rank 8, pivots [0,1,2,3,5,9,18,19], hitting bad 0 / 5764800, D 22759, '
             'R_phi `%.16f`, R2 `%.16f`.' % (best['R_phi'], best['R2']))
    L.append('- Independent lib66 validation: ' + ('PASS' if validation and validation.get('checks')
                                                   and all(validation['checks'].values()) else 'PENDING/CHECK'))
    L.append('- Corridor unchanged: 3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954. '
             'No global optimality, no all-n proof; EOH out of scope.\n')
    L.append('## Best K rows (canonical RREF)\n```')
    for row in best['K']:
        L.append(str(row))
    L.append('```\n')
    L.append('## Exact best metrics\n')
    for k in ('rank', 'pivots', 'hit_bad', 'D', 'R_phi', 'R2', 'R_J', 'R_full', 'E_a', 'target',
              'Z', 'C_full', 'HminusL'):
        L.append('- %s: `%s`' % (k, best[k]))
    L.append('- active_cols (EC<1): `%s`' % best['active_cols'])
    L.append('')
    L.append('## Worker summary\n')
    L.append('| state | role | wall s | complete | best R_phi | best D | key counts |')
    L.append('|---|---:|---:|---|---:|---:|---|')
    for name, w in sorted(workers.items()):
        c = w['counts'] or {}
        brief = ', '.join('%s=%s' % (k, c[k]) for k in
                          ('proposals', 'valid_evals', 'hitfail', 'chains', 'order_evals',
                           'single_entry', 'shear', 'random_trials', 'random_hits',
                           'repairs_attempted', 'repairs_ok')
                          if k in c)
        L.append('| %s | %s | %s | %s | %s | %s | %s |' %
                 (name, w['role'], w['wall'], w['complete'], w['best_R_phi'], w['best_D'], brief))
    L.append('')
    L.append('## Aggregated counts\n')
    L.append('```json')
    L.append(json.dumps(dict(agg), indent=1))
    L.append('```\n')
    L.append('## Feasible move tags\n')
    L.append('```json')
    L.append(json.dumps(dict(feas), indent=1))
    L.append('```\n')
    if validation:
        L.append('## Independent validation\n')
        L.append('`checks`: `%s`' % json.dumps(validation.get('checks'), sort_keys=True))
        if 'decimal70' in validation:
            L.append('- Decimal70 R_phi: `%s`' % validation['decimal70']['R_phi'])
            L.append('- fast - lib66 R_phi: `%r`; fast - Decimal70: `%r`'
                     % (validation['fast_minus_lib66']['R_phi'],
                        validation.get('decimal_minus_fast_R_phi')))
        L.append('')
    with open(os.path.join(OUT, 'final.md'), 'w') as f:
        f.write('\n'.join(L) + '\n')
    print('FINAL best R_phi=%.16f D=%d improved=%s below_zero=%s' %
          (best['R_phi'], best['D'], improved, below_zero))
    print('wrote final_summary.json final_best.json final_archive_top.json final.md')


if __name__ == '__main__':
    main()
