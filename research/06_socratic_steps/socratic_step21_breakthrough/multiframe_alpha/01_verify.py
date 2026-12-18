#!/usr/bin/env python3
"""Step 21 task-7: verify the 367 witness against U_lowe_K6/7/8 and compute basic graph stats.
No code shared with Track M.  Exact integer checks on Z_7^5."""
import json, sys
import numpy as np

ROOT = '/home/callard/shannon'
FR = ROOT + '/research/06_socratic_steps/socratic_step19_blackboard/track_m/frames'
WIT = ROOT + '/external/c7_proof_bundle/certificates/witness_k5_367.json'
OUT = ROOT + '/research/socratic_step21_breakthrough/multiframe_alpha/results'

def load(P):
    return np.loadtxt(P, dtype=np.int64)

def dist(a, b):
    d = np.abs(a - b)
    return np.minimum(d, 7 - d)

def is_indep(S):
    # all pairwise cyclic coordinate distance not all <=1 (i.e. max distance >=2)
    n = len(S)
    bad = 0
    for i in range(n):
        dd = dist(S[i], S[i+1:])
        if len(dd):
            bad += int(np.sum(np.all(dd <= 1, axis=1)))
    return bad

def main():
    w = json.load(open(WIT))
    S = np.array(w['words'], dtype=np.int64)
    assert S.shape == (367, 5), S.shape
    assert len({tuple(x) for x in S.tolist()}) == 367
    out = {'witness': 'witness_k5_367.json', 'size': len(S), 'witness_bad_pairs_self': int(is_indep(S))}
    # also verify every cyclic-distance check exactly: max over coordinates >= 2
    print('witness self-independence bad pairs:', out['witness_bad_pairs_self'], flush=True)
    for K in (6, 7, 8):
        P = load(f'{FR}/U_lowe_K{K}.txt')
        n = len(P)
        code = {tuple(r): i for i, r in enumerate(P.tolist())}
        inS = [code.get(tuple(x), -1) for x in S.tolist()]
        miss = sum(1 for i in inS if i < 0)
        # adjacency (full n x n bool, small)
        D = dist(P[:, None, :], P[None, :, :])
        A = np.all(D <= 1, axis=2)
        np.fill_diagonal(A, False)
        deg = A.sum(1).astype(np.int64)
        # check witness: every pair non-adjacent
        idx = [i for i in inS if i >= 0]
        bad = 0
        for a in range(len(idx)):
            bad += int(A[idx[a], idx[a+1:]].sum())
        # vertices addable to witness (no neighbor in S)
        if miss == 0:
            blocked = A[idx].any(0)
            addable = int(np.sum(~blocked)) - len(idx)
        else:
            addable = None
        m = int(A.sum() // 2)
        st = {'K': K, 'n': n, 'm': m, 'density': m / (n * (n - 1) / 2),
              'deg_mean': float(deg.mean()), 'deg_max': int(deg.max()), 'deg_min': int(deg.min()),
              'witness_missing_from_union': miss, 'witness_in_union': miss == 0,
              'witness_bad_edges_in_union': int(bad), 'witness_addable_vertices': addable}
        out[f'K{K}'] = st
        print(json.dumps(st), flush=True)
        if K == 6:
            # save for reuse by other scripts: adjacency as npz is big; save degree counts only
            np.save(f'{OUT}/adj_K6.npy', A)
    json.dump(out, open(f'{OUT}/verify_witness.json', 'w'), indent=1)
    print('wrote verify_witness.json')

if __name__ == '__main__':
    main()