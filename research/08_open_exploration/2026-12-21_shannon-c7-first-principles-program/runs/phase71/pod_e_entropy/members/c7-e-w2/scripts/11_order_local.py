#!/usr/bin/env python3
"""11_order_local.py -- exhaustive transposition-distance-d order neighborhood.

Key structural observation: for a signed kernel D, if the first L coordinates
already separate all D vectors (conditional collision C_L = 1 at trie depth L),
then R_phi depends only on the ordered first L coordinates.  For the D2069
baseline L=9 (C_i=1 for i>=9).  This worker enumerates every permutation of the
active prefix obtainable by <= --depth transpositions (BFS, deduplicated),
shards the enumeration, and evaluates exact R_phi with the fast prefix trie.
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--shard', type=int, default=0)
    ap.add_argument('--nshards', type=int, default=1)
    ap.add_argument('--depth', type=int, default=3)
    args = ap.parse_args()
    t_start = time.time()
    with open(os.path.join(OUT, 'best_known.json')) as f:
        bk = json.load(f)
    Kbase = np.array(bk['K'], dtype=np.int64) % 7
    rec0 = lib.evaluate(Kbase)
    assert rec0 is not None
    Kbase = np.array(rec0['K'], dtype=np.int64) % 7
    Dbase, wtbase = lib.buildD(Kbase)
    st0 = lib.stats_from_D(Dbase, wtbase)
    EC = st0['EC']
    L = 0
    for i, c in enumerate(EC):
        if c < 1.0 - 1e-13:
            L = i + 1
    assert L >= 1
    wb = lib.U_POW[wtbase.astype(np.int64)]
    Zb = float(wb.sum())
    r = wb / Zb
    Eab = float(np.sum(r * wtbase))
    targetb = Eab * lib.LN1U
    base_val = rphi_only(Dbase, wb, Zb, targetb)
    assert abs(base_val - rec0['R_phi']) < 1e-12
    # BFS over permutations of the active prefix with <= depth transpositions.
    ident = tuple(range(18))
    seen = {ident}
    frontier = [ident]
    edges = [(i, j) for i in range(L) for j in range(i + 1, L)]
    for _ in range(args.depth):
        new = []
        for p in frontier:
            for i, j in edges:
                q = list(p)
                q[i], q[j] = q[j], q[i]
                q = tuple(q)
                if q not in seen:
                    seen.add(q)
                    new.append(q)
        frontier = new
    perms = sorted(seen)
    mine = [p for idx, p in enumerate(perms) if idx % args.nshards == args.shard]
    best_val = base_val
    best_perm = list(ident)
    evals = 0
    for p in mine:
        pp = list(p)
        val = rphi_only(Dbase[:, pp], wb, Zb, targetb)
        evals += 1
        if val < best_val - 1e-14:
            best_val = val
            best_perm = pp
    out = {
        'shard': args.shard, 'nshards': args.nshards, 'depth': args.depth,
        'active_prefix_L': L, 'total_perms_enumerated': len(perms),
        'baseline_R_phi': float(base_val), 'baseline_D': int(len(Dbase)),
        'evals': evals, 'best_R_phi': float(best_val),
        'best_perm': best_perm,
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
    path = os.path.join(OUT, '11_order_local_shard%d.json' % args.shard)
    with open(path + '.tmp', 'w') as f:
        json.dump(out, f)
    os.replace(path + '.tmp', path)
    print('LOCAL ORDER shard %d/%d L=%d perms=%d evals=%d best=%.15f improved=%s sec=%.1f' %
          (args.shard, args.nshards, L, len(perms), evals, best_val, out['improved'],
           time.time() - t_start))


if __name__ == '__main__':
    main()
