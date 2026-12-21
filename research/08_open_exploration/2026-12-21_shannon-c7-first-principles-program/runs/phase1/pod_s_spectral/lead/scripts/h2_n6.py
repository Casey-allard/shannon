#!/usr/bin/env python3
"""H2 test for rho_2 on all unlabeled graphs n<=6 (156 at n=6), built by vertex extension from n=5."""
import itertools, json, sys, time
sys.path.insert(0, 'scripts')
from rho2_sdp import rho2
from h2_small import unlabeled_graphs, canonical_mask, adj_to_mask, mask_to_adj, hom_complement_exists


def extend_unlabeled():
    graphs = {}
    for n in range(1, 6):
        for k, A in enumerate(unlabeled_graphs(n)):
            graphs[(n, k)] = A
    # n=6 from n=5 by adding vertex
    base = unlabeled_graphs(5)
    seen = {}
    for A in base:
        for attach in range(1 << 5):
            B = [row + [0] for row in A] + [[0] * 6]
            for i in range(5):
                if (attach >> i) & 1:
                    B[i][5] = B[5][i] = 1
            cm = canonical_mask(adj_to_mask(B), 6)
            if cm not in seen:
                seen[cm] = mask_to_adj(cm, 6)
    for k, cm in enumerate(sorted(seen)):
        graphs[(6, k)] = seen[cm]
    return graphs


def main():
    t0 = time.time()
    graphs = extend_unlabeled()
    print('total graphs', len(graphs), 'n6', sum(1 for k in graphs if k[0] == 6), flush=True)
    vals = {}
    for i, (key, A) in enumerate(graphs.items()):
        v, info = rho2(A)
        vals[key] = v
        if key[0] == 6 and i % 20 == 0:
            print('rho2 n6 progress', i, round(time.time() - t0, 1), flush=True)
    print('rho2 done', round(time.time() - t0, 1), flush=True)
    json.dump({'rho2': {f'{k[0]}:{k[1]}': v for k, v in vals.items()},
               'graphs': {f'{k[0]}:{k[1]}': A for k, A in graphs.items()}},
              open('outputs/h2_n6_rho.json', 'w'), indent=1)
    keys = list(graphs.keys())
    tol = 1e-5
    violations = []
    pairs = 0
    for ig, kg in enumerate(keys):
        G = graphs[kg]
        for kh in keys:
            H = graphs[kh]
            # cohom order G <= H iff hom(Gbar -> Hbar)
            w = hom_complement_exists(G, H)
            if w is None:
                continue
            pairs += 1
            if vals[kg] > vals[kh] + tol:
                violations.append({'G': kg, 'H': kh, 'rho_G': vals[kg], 'rho_H': vals[kh], 'phi_Gbar_to_Hbar': w})
    print('cohom pairs', pairs, 'violations', len(violations), 'elapsed', round(time.time() - t0, 1), flush=True)
    with open('outputs/h2_n6.json', 'w') as fh:
        json.dump({'nmax': 6, 'tol': tol, 'num_graphs': len(graphs), 'num_cohom_pairs': pairs,
                   'violations': violations, 'rho2': {f'{k[0]}:{k[1]}': v for k, v in vals.items()}}, fh, indent=1)
    for v in violations[:10]:
        print('VIOLATION', v, flush=True)


if __name__ == '__main__':
    main()
