#!/usr/bin/env python3
"""Phase 13: greedy/ILS independent-set search on 2401-vertex m=5 quotient graphs."""
import itertools
import json
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
P = 7
N = 2401
COORDS = np.array(list(itertools.product(range(P), repeat=4)), dtype=np.int64)


def encode(arr):
    return (((arr[:, 0] * P + arr[:, 1]) * P + arr[:, 2]) * P + arr[:, 3]).astype(np.int64)


def build_masks(S4):
    nbr = [0] * N
    for s in S4:
        shifted = (COORDS + s) % P
        idx = encode(shifted)
        # loop per shift; bit OR
        for v in range(N):
            nbr[v] |= 1 << int(idx[v])
    return nbr


def ils(nbr, seed=0, iters=800):
    rng = np.random.default_rng(seed)
    full = (1 << N) - 1

    def fill(base_mask, base_size):
        banned = base_mask
        # all base vertices' neighbor masks
        bits = base_mask
        while bits:
            lsb = bits & -bits
            v = lsb.bit_length() - 1
            banned |= nbr[v]
            bits ^= lsb
        banned |= base_mask
        order = rng.permutation(N)
        S = []
        for vv in order:
            v = int(vv)
            if not ((banned >> v) & 1):
                S.append(v)
                banned |= nbr[v] | (1 << v)
        return S

    S = fill(0, 0)
    best = list(S)
    t0 = time.time()
    for it in range(iters):
        k = int(rng.integers(1, min(4, len(S)) + 1))
        removed = rng.choice(S, size=k, replace=False)
        base_mask = 0
        for v in removed:
            base_mask |= 1 << int(v)
        S2 = fill(base_mask, len(S) - k)
        if len(S2) >= len(S) or rng.random() < 0.02:
            S = S2
        if len(S) > len(best):
            best = list(S)
            print('   iter', it, 'new best', len(best), 'sec', round(time.time() - t0, 1), flush=True)
    return best, time.time() - t0


def main():
    struct = json.load(open(os.path.join(OUT, '01_m5_quotients.json')))
    out = {}
    for key, rec in struct['reps'].items():
        i = rec['index']
        with np.load(os.path.join(OUT, f'S4_R{i:02d}.npz')) as z:
            S4 = z['S4']
        t0 = time.time()
        nbr = build_masks(S4)
        tb = time.time() - t0
        best, ts = ils(nbr, seed=100 + i, iters=700)
        # verify independent
        Acheck = True
        for a in range(len(best)):
            va = best[a]
            for b in range(a + 1, len(best)):
                if (nbr[va] >> best[b]) & 1:
                    Acheck = False
        rec2 = dict(index=i, h=rec['h'], degree=rec['degree'],
                    alpha_lower=len(best), support=[int(x) for x in best],
                    independent_check=Acheck, mask_build_sec=round(tb, 2),
                    ils_sec=round(ts, 2))
        out[key] = rec2
        np.save(os.path.join(OUT, f'ind_R{i:02d}_ils.npy'), np.array(sorted(best)))
        print(key, 'deg', rec['degree'], 'alpha_lower', len(best), 'valid', Acheck,
              'mask_s', round(tb, 1), 'ils_s', round(ts, 1), flush=True)
        with open(os.path.join(OUT, '02_ils_m5.json'), 'w') as f:
            json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
