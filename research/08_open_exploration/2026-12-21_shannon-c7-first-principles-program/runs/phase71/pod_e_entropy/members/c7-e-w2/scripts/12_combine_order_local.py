#!/usr/bin/env python3
"""12_combine_order_local.py -- merge 11_order_local shards, adopt improvement if any."""
import glob
import importlib.util
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
if HERE not in sys.path:
    sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)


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


def main():
    shards = []
    for p in sorted(glob.glob(os.path.join(OUT, '11_order_local_shard*.json'))):
        with open(p) as f:
            shards.append(json.load(f))
    assert shards
    shards.sort(key=lambda d: d['shard'])
    best = min(shards, key=lambda d: d['best_R_phi'])
    base = shards[0]['baseline_R_phi']
    summary = {
        'nshards': len(shards), 'depth': shards[0]['depth'],
        'active_prefix_L': shards[0]['active_prefix_L'],
        'total_perms_enumerated': max(d['total_perms_enumerated'] for d in shards),
        'evals_total': int(sum(d['evals'] for d in shards)),
        'seconds_total_worker': float(sum(d['seconds'] for d in shards)),
        'baseline_R_phi': float(base),
        'best_R_phi': float(best['best_R_phi']),
        'best_perm': best['best_perm'],
        'improved': bool(best['best_R_phi'] < base - 1e-12),
        'shard_bests': {str(d['shard']): d['best_R_phi'] for d in shards},
    }
    if summary['improved']:
        Kc = np.array(best['candidate_K'], dtype=np.int64)
        rec = lib.evaluate(Kc, use_cache=False)
        assert rec is not None
        crec = compact(rec)
        assert abs(crec['R_phi'] - best['candidate_R_phi_full']) < 1e-10
        summary['candidate_full'] = crec
        # include an archive of a few runner-up improved shards if present
        state = {'role': 21, 'best': crec, 'best_n18': crec,
                 'archive_top': [crec],
                 'counts': {'order_local_evals': summary['evals_total'], 'improvements': 1},
                 'chains': 1, 'wall': summary['seconds_total_worker'], 'complete': True}
        with open(os.path.join(OUT, 'w21_state.json'), 'w') as f:
            json.dump(state, f)
        bpath = os.path.join(OUT, 'best_known.json')
        try:
            with open(bpath) as f:
                cur = json.load(f)
        except Exception:
            cur = None
        if cur is None or crec['R_phi'] < float(cur.get('R_phi', 9e9)) - 1e-12:
            tmp = bpath + '.tmp.local'
            with open(tmp, 'w') as f:
                json.dump(crec, f)
            os.replace(tmp, bpath)
    with open(os.path.join(OUT, '11_order_local.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    print('LOCAL ORDER COMBINED depth=%d L=%d perms=%d evals=%d best=%.15f baseline=%.15f improved=%s' %
          (summary['depth'], summary['active_prefix_L'], summary['total_perms_enumerated'],
           summary['evals_total'], summary['best_R_phi'], summary['baseline_R_phi'],
           summary['improved']))


if __name__ == '__main__':
    main()
