#!/usr/bin/env python3
"""Exhaustive H2 (cohomomorphism monotonicity) test for rho_2 on all unlabeled graphs n<=5."""
import itertools, json, sys, time
import numpy as np
sys.path.insert(0, 'scripts')
from rho2_sdp import rho2, edges_of, cycle, complete, edgeless, path


def permute_mask(mask, perm, n):
    # adjacency bitmask over pairs (i<j) index
    out = 0
    bit = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (mask >> bit) & 1:
                a, b = perm[i], perm[j]
                if a > b:
                    a, b = b, a
                idx = pair_index(a, b)
                out |= (1 << idx)
            bit += 1
    return out


def pair_index(i, j):
    # index of pair i<j in lexicographic order
    return i * (2 * N_CUR - i - 1) // 2 + (j - i - 1)


N_CUR = 0


def pair_index_n(i, j, n):
    return i * (2 * n - i - 1) // 2 + (j - i - 1)


def mask_to_adj(mask, n):
    A = [[0] * n for _ in range(n)]
    bit = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (mask >> bit) & 1:
                A[i][j] = A[j][i] = 1
            bit += 1
    return A


def adj_to_mask(A):
    n = len(A)
    mask = 0; bit = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j]:
                mask |= 1 << bit
            bit += 1
    return mask


def canonical_mask(mask, n):
    best = None
    for perm in itertools.permutations(range(n)):
        out = 0; bit = 0
        for i in range(n):
            for j in range(i + 1, n):
                if (mask >> bit) & 1:
                    a, b = perm[i], perm[j]
                    if a > b:
                        a, b = b, a
                    out |= 1 << pair_index_n(a, b, n)
                bit += 1
        if best is None or out < best:
            best = out
    return best


def unlabeled_graphs(n):
    m = n * (n - 1) // 2
    seen = {}
    for mask in range(1 << m):
        cm = canonical_mask(mask, n)
        if cm not in seen:
            seen[cm] = mask_to_adj(cm, n)
    return list(seen.values())


def hom_complement_exists(H, G):
    """Exists phi: V(H) -> V(G) such that non-edges of H map to non-edges of G
    (i.e. graph homomorphism Hbar -> Gbar).
    Return a witness mapping or None."""
    nh, ng = len(H), len(G)
    # non-neighbours (excluding self) in H: must map to distinct non-adjacent in G
    nonadj_H = [[b for b in range(nh) if b != a and not H[a][b]] for a in range(nh)]
    # order vertices of H by degree descending (most constrained first)
    order = sorted(range(nh), key=lambda a: -len(nonadj_H[a]))
    phi = [-1] * nh
    used = [False] * ng

    def bt(pos):
        if pos == nh:
            return True
        a = order[pos]
        for g in range(ng):
            if used[g]:
                continue
            ok = True
            for b in range(nh):
                if phi[b] != -1 and b in nonadj_H[a]:
                    # a,b nonadjacent in H -> phi[a],phi[b] must be nonadjacent in G and distinct (already distinct)
                    if G[g][phi[b]] or G[phi[b]][g]:
                        ok = False
                        break
            if ok:
                phi[a] = g; used[g] = True
                if bt(pos + 1):
                    return True
                phi[a] = -1; used[g] = False
        return False

    if bt(0):
        return list(phi)
    return None


def main():
    tol = 1e-5
    graphs = {}
    for n in range(1, 6):
        gs = unlabeled_graphs(n)
        print('n', n, 'unlabeled', len(gs), flush=True)
        for k, A in enumerate(gs):
            graphs[(n, k)] = A
    print('total graphs', len(graphs), flush=True)
    vals = {}
    for key, A in graphs.items():
        v, info = rho2(A)
        vals[key] = v
    print('computed rho2 for all', flush=True)
    # H2 checks across all pairs G <=_c H
    keys = list(graphs.keys())
    pairs = 0; violations = []; tested = 0
    for kg in keys:
        G = graphs[kg]
        for kh in keys:
            H = graphs[kh]
            w = hom_complement_exists(G, H)  # hom(Gbar -> Hbar) => G <= H, f(G) <= f(H)
            if w is None:
                continue
            pairs += 1
            tested += 1
            if vals[kg] > vals[kh] + tol:
                violations.append({'G': kg, 'H': kh, 'rho_G': vals[kg], 'rho_H': vals[kh], 'witness_phi_H_to_G': w})
    print('cohom pairs', pairs, 'violations', len(violations), flush=True)
    out = {
        'nmax': 5, 'tol': tol,
        'rho2': {f'{k[0]}:{k[1]}': v for k, v in vals.items()},
        'num_cohom_pairs': pairs,
        'violations': violations,
        'graphs': {f'{k[0]}:{k[1]}': graphs[k] for k in keys},
    }
    with open('outputs/h2_small.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    for v in violations[:10]:
        print('VIOLATION', v, flush=True)


if __name__ == '__main__':
    t = time.time(); main(); print('elapsed', time.time() - t, flush=True)
