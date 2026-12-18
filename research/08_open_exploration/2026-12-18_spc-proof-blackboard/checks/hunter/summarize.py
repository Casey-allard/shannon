#!/usr/bin/env python3
"""Collect the per-s hunt results into one table and write exact-verification specs for the lowest below-line points.
Usage: summarize.py summary.json hunt_s0.57.json hunt_s0.58.json ...
"""
import json
import sys
from fractions import Fraction
from pathlib import Path

OUT = Path(sys.argv[1])
line = json.loads(Path('line_all.json').read_text())
rows = []
for f in sys.argv[2:]:
    d = json.loads(Path(f).read_text())
    s = d['s']
    sb = d['sub_best'] or {}
    # lowest-C1 below-line point among SUB chain ends
    free_ends = [(e['end'][2], e['end'][1] - d['T'], e['end'][0]) for e in d['free']]
    neg_free = [x for x in free_ends if x[0] < 0]
    r = {'s': s, 'T': d['T'], 'pool': d['pool_size'], 'pool_below': d['pool_below_T'], 'pool_min_C1_below': d['pool_min_C1_below_T'],
         'pool_min_C1_all': d['pool_min_C1_all'], 'product_C1': (d['product_point'] or {}).get('C1'),
         'sub_min_C1': d['sub_min_C1'], 'sub_best_support': sb.get('support'), 'sub_best_m': sb.get('m'),
         'sub_best_m_minus_T': sb.get('m_minus_T'), 'sub_best_lambda_min': sb.get('lambda_min'),
         'below_points_min_C1': d['below_points_min_C1'], 'free_min_C1': d['free_min_C1'],
         'free_ends': free_ends, 'free_negative_ends': neg_free,
         'dual_summary': {k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != 'S'})
                          for k, v in d['dual_summary'].items()},
         'sub_chain_ends': sorted((e['end'][2], e['end'][1] - d['T'], e['end'][0]) for e in d['sub']),
         'seconds': d['seconds']}
    rows.append(r)
    spec = {'s': str(Fraction(s).limit_denominator(1000)), 'n2_support': line[str(round(s, 6))]['m2_support'],
            'points': [{'label': 'sub_best_s%s' % s, 'support': sb['S']}] if sb else []}
    # add the 3 lowest distinct SUB ends
    ends = sorted(d['sub'], key=lambda e: e['end'][2])
    seen = {tuple(sb.get('S', []))}
    for k, e in enumerate(ends):
        if tuple(e['end_support']) not in seen and len(spec['points']) < 4:
            seen.add(tuple(e['end_support']))
            spec['points'].append({'label': 'sub_end%d_s%s' % (k, s), 'support': e['end_support']})
    Path('exact_spec_s%s.json' % s).write_text(json.dumps(spec) + '\n')
    print('s=%.3f T=%.10f pool %d (%d below) | pool min C1 below %.4f | SUB min C1 %.5f (|S|=%s m-T=%.2e lam=%.1e) | '
          'all below-line pts min C1 %.5f | FREE min C1 %.5f (neg ends above line: %s) | DUAL %s' % (
              s, d['T'], d['pool_size'], d['pool_below_T'], d['pool_min_C1_below_T'], d['sub_min_C1'], sb.get('support'),
              sb.get('m_minus_T', float('nan')), sb.get('lambda_min', float('nan')), d['below_points_min_C1'], d['free_min_C1'],
              ['%.4f@%+.1e' % (a, b) for a, b, _ in neg_free], r['dual_summary']))
OUT.write_text(json.dumps(rows, indent=1) + '\n')
