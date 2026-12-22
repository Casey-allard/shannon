#!/usr/bin/env python3
"""09_order_deep.py -- exhaustive depth-2 coordinate-order neighborhood of best_known.

For each pair of distinct transpositions (a,b),(c,d) of the 18 coordinates,
evaluate exact R_phi in the resulting order using the fast R_phi-only prefix
trie (same evaluator as 04_order_sa.py).  Overlapping swap pairs are evaluated
in both composition orders (3-cycles in both orientations); disjoint pairs
commute and are evaluated once.  Reads best_known.json once; writes only
outputs/09_order_deep*.json (and w20_state.json only from the combine step).
"""
import argparse
import importlib.util
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, 'outputs')
if HERE not in sys.path:
    sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('n18lib', os.path.join(HERE, 'n18_lib.py'))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
POWS = (7 ** np.arange(17, -1, -1)).astype(np.int64)


def compact(rec):
    return {
        'K': [[int(x) for x in row] for row in rec['K']],
        'pivots': [int(x) for x in rec['pivots']],
        'rank': int(rec.get('rank', 6)),
        'hit_bad': int(rec.get('hit_bad', 0)),
        'D': int(rec['D']), 'Z': float(rec['Z']), 'E_a': float(rec['E_a']),
        'target': float(rec['target']), 'C_full': float(rec['C_full']),
        'R_phi': float(rec['R_phi']), 'R2': float(rec['R2']),
        'R_J': float(rec['R_J']), 'R_full': float(rec['R_full']),
    }


def rphi_only(D, w, Z, target):
    r = w / Z
    keys_all = D.astype(np.int64) @ POWS
    order = np.argsort(keys_all, kind='stable')
    keys = keys_all[order]
    wk = r[order]
    Ephi_sum = 0.0
    for i in range(18):
        div_child = int(7 ** (17 - i))
        cc = keys // div_child
        ch_start = np.flatnonzero(np.r_[True, cc[1:] != cc[:-1]])
        cw = np.add.reduceat(wk, ch_start)
        if i == 0:
            gm = np.array([1.0])
            parent_idx = np.zeros(len(cw), dtype=np.int64)
        else:
            div_parent = int(7 ** (18 - i))
            pc = keys // div_parent
            pstart = np.flatnonzero(np.r_[True, pc[1:] != pc[:-1]])
            gm = np.add.reduceat(wk, pstart)
            parent_idx = np.searchsorted(pstart, ch_start, side='right') - 1
        sumsq = np.bincount(parent_idx, weights=cw * cw, minlength=len(gm))
        C = sumsq / (gm * gm)
        Ephi_sum += float(np.sum(gm * lib.phi7(C)))
    return Ephi_sum - target


def perm_from_two(sw1, sw2):
    p = list(range(18))
    i, j = sw1
    p[i], p[j] = p[j], p[i]
    i, j = sw2
    p[i], p[j] = p[j], p[i]
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--shard', type=int, default=0)
    ap.add_argument('--nshards', type=int, default=1)
    ap.add_argument('--seconds', type=float, default=300.0)
    args = ap.parse_args()
    t_start = time.time()
    with open(os.path.join(OUT, 'best_known.json')) as f:
        bk = json.load(f)
    Kbase = np.array(bk['K'], dtype=np.int64) % 7
    rec0 = lib.evaluate(Kbase)
    assert rec0 is not None
    Kbase = np.array(rec0['K'], dtype=np.int64) % 7
    Dbase, wtbase = lib.buildD(Kbase)
    wb = lib.U_POW[wtbase.astype(np.int64)]
    Zb = float(wb.sum())
    r = wb / Zb
    Eab = float(np.sum(r * wtbase))
    targetb = Eab * lib.LN1U
    base_val = rphi_only(Dbase, wb, Zb, targetb)
    assert abs(base_val - rec0['R_phi']) < 1e-12
    edges = [(i, j) for i in range(18) for j in range(i + 1, 18)]
    best_val = base_val
    best_perm = list(range(18))
    best_pair = None
    evals = 0
    for ai, e1 in enumerate(edges):
        if ai % args.nshards != args.shard:
            continue
        for bi in range(ai + 1, len(edges)):
            if time.time() - t_start > args.seconds:
                break
            e2 = edges[bi]
            overl = len(set(e1) | set(e2)) < 4
            p = perm_from_two(e1, e2)
            val = rphi_only(Dbase[:, p], wb, Zb, targetb)
            evals += 1
            if val < best_val - 1e-14:
                best_val = val; best_perm = p; best_pair = [list(e1), list(e2), 0]
            if overl:
                q = perm_from_two(e2, e1)
                val2 = rphi_only(Dbase[:, q], wb, Zb, targetb)
                evals += 1
                if val2 < best_val - 1e-14:
                    best_val = val2; best_perm = q; best_pair = [list(e2), list(e1), 1]
        if time.time() - t_start > args.seconds:
            break
    out = {
        'shard': args.shard, 'nshards': args.nshards,
        'baseline_R_phi': float(base_val), 'baseline_D': int(len(Dbase)),
        'evals': evals, 'best_R_phi': float(best_val),
        'best_perm': best_perm, 'best_pair': best_pair,
        'improved': bool(best_val < base_val - 1e-12),
        'seconds': round(time.time() - t_start, 3),
        'K_base': [[int(x) for x in row] for row in Kbase],
    }
    if best_val < base_val - 1e-12:
        Kord = Kbase[:, best_perm] % 7
        rr = lib.rref_mod7(Kord)
        assert rr is not None
        st = lib.stats_from_D(Dbase[:, best_perm], wtbase)
        recd = {'K': rr[0], 'pivots': rr[1], 'rank': 6, 'hit_bad': 0}
        recd.update(st)
        out['candidate_K'] = [[int(x) for x in row] for row in rr[0]]
        out['candidate_R_phi_full'] = float(recd['R_phi'])
    path = os.path.join(OUT, '09_order_deep_shard%d.json' % args.shard)
    with open(path + '.tmp', 'w') as f:
        json.dump(out, f)
    os.replace(path + '.tmp', path)
    print('SHARD %d/%d evals=%d best=%.15f improved=%s sec=%.1f' %
          (args.shard, args.nshards, evals, best_val, out['improved'], time.time() - t_start))


if __name__ == '__main__':
    main()
