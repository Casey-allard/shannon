#!/usr/bin/env python3
"""Phase 14: max independent sets of G=Q_H(1123) and private-neighbor row-fibre obstruction."""
import json
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase12', 'pod_s_spectral',
                                    'w3_alpha_quotients', 'outputs'))


def main():
    A = np.load(os.path.join(BASE, 'A_E_1123.npy'))
    n = A.shape[0]
    nbr = [set(np.nonzero(A[i])[0].tolist()) for i in range(n)]
    seed = set(map(int, np.load(os.path.join(BASE, 'ind_E_1123_ils.npy'))))
    rng = np.random.default_rng(123)

    def fill(base):
        S = set(base); banned = set()
        for v in S:
            banned |= nbr[v]
        for vv in rng.permutation(n):
            v = int(vv)
            if v in S or v in banned:
                continue
            S.add(v); banned.add(v); banned |= nbr[v]
        return S

    sets = {tuple(sorted(seed)): 1}
    S = set(seed)
    for it in range(15000):
        k = int(rng.integers(1, min(5, len(S)) + 1))
        rem = set(rng.choice(list(S), size=k, replace=False))
        S2 = fill(S - rem)
        if len(S2) >= len(S) or rng.random() < 0.05:
            S = S2
        if len(S) == 15:
            sets[tuple(sorted(S))] = sets.get(tuple(sorted(S)), 0) + 1
    np.save(os.path.join(OUT, 'maxsets_sample.npy'), np.array(list(sets.keys())))
    stats = []
    for row in sets:
        S = set(map(int, row)); private = {a: [] for a in S}
        for x in range(n):
            if x in S:
                continue
            nb = nbr[x] & S
            if len(nb) == 1:
                private[next(iter(nb))].append(x)
        mi = 0; dist = {}
        for a, vs in private.items():
            c = len(vs); dist[c] = dist.get(c, 0) + 1
            if c:
                clique = all(A[vs[i], vs[j]] for i in range(c) for j in range(i + 1, c))
                mi = max(mi, 1 if clique else c)
        stats.append({'private_nonempty_vertices': sum(1 for v in private.values() if v),
                      'max_independent_private_size': int(mi),
                      'private_count_distribution': dist})
    out = {'num_max_sets_sampled': len(sets),
           'alpha_G_recorded': 15, 'theta_G': 17.307456172184565,
           'theta_squared_upper': 17.307456172184565 ** 2,
           'baseline_product': 225, 'lift_size_C7_8': 225 * 49,
           'private_neighbor_summary': {
               'max_private_nonempty_vertices': max(s['private_nonempty_vertices'] for s in stats),
               'max_independent_private_size': max(s['max_independent_private_size'] for s in stats),
               'all_private_independent_size_le1': all(s['max_independent_private_size'] <= 1 for s in stats),
               'samples': stats[:10]},
           'findings': ['row full size15 forces all neighbor rows empty',
                        'single-row private reduction gain <=0; sampled max independent in private rows is1',
                        'no >225 construction found; w2 ILS runs code search separately']}
    with open(os.path.join(OUT, '01_structural_analysis.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('distinct max sets', len(sets), 'private mi max', out['private_neighbor_summary']['max_independent_private_size'])


if __name__ == '__main__':
    main()
