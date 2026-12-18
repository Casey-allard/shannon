#!/usr/bin/env python3
"""
Option B (opus-lb-architect): Disjoint-union capacity gadgets around a 367-crystal.

Direct-hit statement: if a maximum independent set I of C_7^{x5} admits disjoint
"lossless imperfect gadgets" H_1..H_p (H_c = G[K_c u Y_c], K_c subset I, Y_c outside I,
N_I(Y_c) subset K_c, gadgets pairwise non-adjacent) then by Shannon's disjoint-union
inequality  Theta(C_7)^5 >= Theta(G[I u Y]) >= (367 - sum|K_c|) + sum Theta(H_c),
so total gain  sum (Theta(H_c) - |K_c|) >= 0.5185 beats Wave25 (3.258839^5 = 367.5185).

This script enumerates all candidate K (connected unions of port hyperedges N_I(v),
|K| <= KMAX), builds the maximal gadget H_K (Y_K = all v with N_I(v) subset K),
filters perfect-type gadgets by exact clique cover chi_bar(H_K) == |K|, and for
survivors computes alpha(H_K) and alpha(H_K x H_K) exactly (HiGHS MILP).
"""
import sys, itertools, json, glob, os, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

N = 16807
W = np.array([2401, 343, 49, 7, 1])
COORDS = np.array(list(itertools.product(range(7), repeat=5)))
OFFS = np.array([o for o in itertools.product((-1, 0, 1), repeat=5) if any(o)])
NB = ((COORDS[:, None, :] + OFFS[None, :, :]) % 7) @ W  # (N,242)


def adj(u, v):
    d = np.abs(COORDS[u] - COORDS[v]) % 7
    return u != v and bool(np.all((d <= 1) | (d == 6)))


def load_txt(path):
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    n = int(rows[0][0]); pts = np.array([[int(x) for x in r] for r in rows[1:1 + n]])
    return (pts @ W).tolist()


def load_all():
    base = '/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/'
    sets = {}
    for p in sorted(glob.glob(base + 'track1c_b5_and_t2/crystals_367/*n367*.txt')):
        sets[os.path.basename(p)[:-4]] = load_txt(p)
    d = json.load(open(base + 'track1b_q3/baseR5_data.json'))
    for k in ('I_tandon', 'X_tandon'):
        sets[k] = list(d[k])
    return sets


def check_indep(I):
    S = set(I)
    for v in I:
        for u in NB[v]:
            if u in S:
                return False
    return True


# ---------- small exact graph tools ----------
def max_cliques(n, A):
    """Bron-Kerbosch with pivot; A = list of neighbor sets."""
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(R); return
        u = max(P | X, key=lambda w: len(A[w] & P))
        for v in list(P - A[u]):
            bk(R | {v}, P & A[v], X & A[v]); P = P - {v}; X = X | {v}
    bk(frozenset(), set(range(n)), set())
    return out


def alpha_milp(n, cliques, time_limit=120):
    c = -np.ones(n)
    if cliques:
        M = np.zeros((len(cliques), n))
        for r, C in enumerate(cliques):
            M[r, list(C)] = 1
        cons = [LinearConstraint(M, -np.inf, 1)]
    else:
        cons = []
    res = milp(c, constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1),
               options={'time_limit': time_limit, 'disp': False})
    return int(round(-res.fun)), res


def clique_cover_number(n, A, ub):
    """exact chromatic number of complement (backtracking), early exit if <= target."""
    comp = [set(range(n)) - A[v] - {v} for v in range(n)]
    order = sorted(range(n), key=lambda v: -len(comp[v]))
    best = [ub]
    col = [-1] * n
    def rec(i, k):
        if k >= best[0]:
            return
        if i == n:
            best[0] = k; return
        v = order[i]
        used = {col[w] for w in comp[v] if col[w] >= 0}
        for c in range(k):
            if c not in used:
                col[v] = c; rec(i + 1, k); col[v] = -1
        col[v] = k; rec(i + 1, k + 1); col[v] = -1
    rec(0, 0)
    return best[0]


def strong_square_cliques(n, cl):
    return [frozenset(a * n + b for a in C1 for b in C2) for C1 in cl for C2 in cl]


# ---------- gadget scan ----------
def scan(name, I, KMAX=4, verbose=True):
    inI = np.zeros(N, bool); inI[I] = True
    NI = {}
    for v in range(N):
        if inI[v]:
            continue
        s = frozenset(int(u) for u in NB[v] if inI[u])
        NI[v] = s
    hyper = {}
    for v, s in NI.items():
        if len(s) <= KMAX:
            hyper.setdefault(s, []).append(v)
    S1 = [v for v, s in NI.items() if len(s) == 1]
    # enumerate connected unions of hyperedges with |K|<=KMAX
    hedges = [h for h in hyper if len(h) >= 1]
    by_vertex = {}
    for h in hedges:
        for x in h:
            by_vertex.setdefault(x, []).append(h)
    Ks = set(hedges)
    frontier = set(hedges)
    while frontier:
        new = set()
        for K in frontier:
            for x in K:
                for h in by_vertex[x]:
                    U = K | h
                    if len(U) <= KMAX and U not in Ks:
                        new.add(U)
        Ks |= new; frontier = new
    Ks = [K for K in Ks if len(K) >= 2]
    results = []
    t0 = time.time()
    for K in Ks:
        Y = sorted(set(v for h in hyper if h <= K for v in hyper[h]))
        verts = sorted(K) + Y
        n = len(verts)
        A = [set() for _ in range(n)]
        for a in range(n):
            for b in range(a + 1, n):
                if adj(verts[a], verts[b]):
                    A[a].add(b); A[b].add(a)
        k = len(K)
        cc = clique_cover_number(n, A, ub=n + 1) if n <= 40 else None
        if cc is not None and cc <= k:
            continue
        cl = max_cliques(n, A)
        aH, _ = alpha_milp(n, cl)
        a2, _ = alpha_milp(n * n, strong_square_cliques(n, cl))
        rec = dict(K=sorted(K), Y=Y, n=n, k=k, chibar=cc, alpha=aH, alpha2=a2,
                   gain2=a2 ** 0.5 - k)
        results.append(rec)
        if verbose and (a2 > k * k or aH > k):
            print(f"  [{name}] K={sorted(K)} |Y|={len(Y)} chibar={cc} alpha={aH} alpha2={a2} "
                  f"gain>=sqrt={a2**0.5-k:.4f}", flush=True)
    return dict(name=name, S1=len(S1), nK=len(Ks), results=results, hyper_sizes={
        s: sum(1 for h in hyper if len(h) == s) for s in range(1, KMAX + 1)}, secs=time.time() - t0)


if __name__ == '__main__':
    KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    sets = load_all()
    allres = {}
    for name, I in sets.items():
        ok = check_indep(I) and len(set(I)) == 367
        print(f"== {name}: |I|={len(set(I))} indep={ok}", flush=True)
        if not ok:
            continue
        r = scan(name, I, KMAX)
        good = [x for x in r['results'] if x['alpha2'] > x['k'] ** 2]
        print(f"   |S1|={r['S1']} hyper={r['hyper_sizes']} #K={r['nK']} imperfect-cand={len(r['results'])} "
              f"gainful={len(good)} ({r['secs']:.1f}s)", flush=True)
        allres[name] = r
    json.dump(allres, open(f'/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/opus_lb/gadget_scan_K{KMAX}.json', 'w'),
              default=list, indent=1)
