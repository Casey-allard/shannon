#!/usr/bin/env python3
"""09_finalize.py -- aggregate all Phase71 w1 worker states, select the global
best, publish it to outputs/best_known.json, and write concise final artifacts.

Writes: outputs/final_best.json, outputs/final_summary.json,
        outputs/final_archive_top.json, outputs/best_known.json.
No mathematical evaluation happens here; 06_validate_candidate.py independently
validates the selected best afterwards.
"""
import glob
import json
import os
import re
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
BASE_RPHI = 0.8201487036600299


def loadj(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def savej(path, obj):
    tmp = path + '.tmp.%d' % os.getpid()
    with open(tmp, 'w') as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, path)


def sig_of(rec):
    return tuple(sum([[int(x) for x in row] for row in rec['K']], []))


def main():
    base = loadj(os.path.join(OUT, 'baseline_best_known.json'))
    assert base is not None
    cands = [dict(base, _src='baseline_best_known.json')]
    bk = loadj(os.path.join(OUT, 'best_known.json'))
    if bk is not None:
        cands.append(dict(bk, _src='best_known.json'))
    workers = {}
    state_files = sorted(glob.glob(os.path.join(OUT, 'w*_state.json')))
    for p in state_files:
        nm = os.path.basename(p)
        d = loadj(p)
        if not isinstance(d, dict):
            continue
        info = {
            'state_file': nm,
            'role': d.get('role'),
            'wall': d.get('wall'),
            'complete': d.get('complete'),
            'counts': d.get('counts') or {},
            'chains': d.get('chains', d.get('chain')),
            'trial': d.get('trial'),
        }
        if isinstance(d.get('best'), dict):
            info['best_R_phi'] = d['best'].get('R_phi')
            info['best_D'] = d['best'].get('D')
        if isinstance(d.get('best_n18'), dict):
            info['best_n18_R_phi'] = d['best_n18'].get('R_phi')
        workers[nm] = info
        for key in ('best', 'best_n18'):
            r = d.get(key)
            if isinstance(r, dict) and len(r.get('K', [])) == 6 and len(r['K'][0]) == 18 \
                    and 'R_phi' in r and 'D' in r:
                cands.append(dict(r, _src=nm + ':' + key))
        if isinstance(d.get('archive_top'), list):
            for q, r in enumerate(d['archive_top'][:80]):
                if isinstance(r, dict) and len(r.get('K', [])) == 6 and len(r['K'][0]) == 18 \
                        and 'R_phi' in r and 'D' in r:
                    cands.append(dict(r, _src=nm + ':arch%d' % q))
    # distinct candidates by K signature (keep the best float value for each)
    seen = set()
    uniq = []
    for r in sorted(cands, key=lambda x: x['R_phi']):
        sg = sig_of(r)
        if sg in seen:
            continue
        seen.add(sg)
        uniq.append(r)
    base_sig = sig_of(base)
    # global best: only a candidate below baseline by >1e-10 counts as an improvement;
    # avoid claiming sub-1e-14 floating-point ties (the same-subspace re-evaluations).
    improving = [r for r in uniq if r['R_phi'] < BASE_RPHI - 1e-10]
    if improving:
        best = min(improving, key=lambda r: r['R_phi'])
    else:
        best = dict(base, _src='baseline_best_known.json')
    nonbase = [r for r in uniq if sig_of(r) != base_sig and r.get('R_phi') is not None]
    closest = None
    if nonbase:
        c = min(nonbase, key=lambda r: r['R_phi'])
        closest = {k: c.get(k) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'D', 'pivots', 'K')}
        closest['source'] = c.get('_src')
        closest['delta_vs_baseline'] = c['R_phi'] - BASE_RPHI
    top = []
    for r in uniq[:60]:
        top.append({
            'R_phi': r['R_phi'], 'R2': r.get('R2'), 'R_J': r.get('R_J'),
            'R_full': r.get('R_full'), 'D': r['D'], 'pivots': r.get('pivots'),
            'K': r['K'], 'source': r.get('_src'),
        })
    final_best = {k: v for k, v in best.items() if k != '_src'}
    final_best['source'] = best.get('_src')
    # secondary Pareto extremes among all distinct evaluated candidates seen in archives
    sec = {}
    for metric in ('R2', 'R_J', 'R_full'):
        vals = [r for r in uniq if r.get(metric) is not None]
        if vals:
            m = min(vals, key=lambda r: r[metric])
            sec['min_' + metric] = {
                'value': m[metric], 'R_phi': m['R_phi'], 'D': m['D'],
                'R2': m.get('R2'), 'R_J': m.get('R_J'), 'R_full': m.get('R_full'),
                'source': m.get('_src'),
            }
    # publish best to best_known.json
    savej(os.path.join(OUT, 'final_best.json'), final_best)
    savej(os.path.join(OUT, 'final_archive_top.json'), top)
    savej(os.path.join(OUT, 'best_known.json'), final_best)

    # parse improvement / milestone lines from logs
    milestones = []
    for lp in sorted(glob.glob(os.path.join(OUT, '*.log'))):
        try:
            with open(lp) as f:
                lines = f.read().splitlines()
        except Exception:
            continue
        for ln in lines:
            if ('IMPROVED' in ln or 'PEER BEST' in ln or 'FILE BEST' in ln
                    or 'PEER GLOBAL BEST' in ln or 'POLISH IMPROVED' in ln
                    or 'LIFT IMPROVED' in ln):
                milestones.append({'log': os.path.basename(lp), 'line': ln})
    # polish summary if present
    polish = loadj(os.path.join(OUT, '08_polish.json'))
    polish_summary = None
    if isinstance(polish, dict):
        polish_summary = {
            'input_R_phi': polish.get('input_R_phi'), 'final_R_phi': polish.get('final_R_phi'),
            'final_D': polish.get('final_D'), 'improved': polish.get('improved'),
            'rounds': len(polish.get('rounds', [])), 'wall_s': polish.get('wall_s'),
            'ordered_improvements': polish.get('ordered_improvements'),
        }
    summary = {
        'member': 'c7-pod-e/p71-w1', 'phase': 71,
        'baseline': {
            'R_phi': base['R_phi'], 'D': base['D'], 'rank': base.get('rank'),
            'pivots': base.get('pivots'), 'hit_bad': base.get('hit_bad'),
            'R2': base.get('R2'), 'R_J': base.get('R_J'), 'R_full': base.get('R_full'),
            'Z': base.get('Z'), 'E_a': base.get('E_a'), 'target': base.get('target'),
            'C_full': base.get('C_full'),
        },
        'best': {
            'R_phi': final_best['R_phi'], 'D': final_best['D'],
            'pivots': final_best.get('pivots'), 'R2': final_best.get('R2'),
            'R_J': final_best.get('R_J'), 'R_full': final_best.get('R_full'),
            'Z': final_best.get('Z'), 'E_a': final_best.get('E_a'),
            'target': final_best.get('target'), 'C_full': final_best.get('C_full'),
            'K': final_best['K'], 'source': final_best.get('source'),
        },
        'below_baseline': bool(final_best['R_phi'] < BASE_RPHI - 1e-12),
        'delta_vs_baseline': final_best['R_phi'] - BASE_RPHI,
        'R_phi_le_0': bool(final_best['R_phi'] <= 0.0),
        'workers': workers,
        'n_state_files': len(state_files),
        'n_distinct_candidates': len(uniq),
        'archive_top_sources': [(r['D'], r['R_phi'], r.get('_src')) for r in uniq[:15]],
        'milestones': milestones,
        'closest_nonbaseline_candidate': closest,
        'numeric_tie_tolerance': 1e-10,
        'secondary_metric_extremes': sec,
        'polish': polish_summary,
        'logs': sorted(os.path.basename(x) for x in glob.glob(os.path.join(OUT, '*.log'))),
    }
    savej(os.path.join(OUT, 'final_summary.json'), summary)
    print('FINALIZE best R_phi', repr(final_best['R_phi']), 'D', final_best['D'],
          'R2', final_best.get('R2'), 'source', final_best.get('source'))
    print('below_baseline', summary['below_baseline'],
          'delta', summary['delta_vs_baseline'], 'n_state_files', len(state_files),
          'distinct', len(uniq))
    for nm, w in workers.items():
        print(' ', nm, 'role', w['role'], 'complete', w['complete'], 'wall', w['wall'],
              'best', w.get('best_R_phi'), 'counts_keys', len(w['counts']))
    print('milestones', len(milestones))


if __name__ == '__main__':
    main()
