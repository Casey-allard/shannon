"""Exact best mixed routing energy Gamma* per optimal 33-code atlas (r12 §7).
Gamma* = max_{K in conv(legal loops)} min_sigma [1/2 + sigma^T K sigma/(2a)]
       = min_{q dist on cuts} max_{loop P} E_q[#{i: sigma_i = sigma_{P(i)}}]/a   (finite minimax; LP, HiGHS).
Cuts: sigma and -sigma give the same cost, so 2^(a-1) = 512 cut variables. Every tensor-stable routing bound is <= Gamma* <= D/a.
Usage: v_r12_gamma_star.py [max_orbits] [complete]"""
import sys, time, itertools, json
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census')
from check import vertices, confusable
from check_routing import loop_permutations, raw_bags
A = 10
CUTS = np.array([c << 1 for c in range(2 ** (A - 1))], dtype=np.int64)   # bit 0 fixed to 0 (sigma ~ -sigma); bits = sign labels
POP = np.array([bin(i).count('1') for i in range(1 << A)], dtype=np.int64)
J = np.full((A, A), 1.0 / A)
def permuted(cuts, P):
    """bit i of result = bit P[i] of cut, i.e. sigma o P, via bit gathers on int masks"""
    out = np.zeros_like(cuts)
    for i, j in enumerate(P):
        out |= ((cuts >> j) & 1) << i
    return out
def gamma_star(loops, a=A, cuts=None):
    P = sorted(loops); cuts = CUTS if cuts is None else cuts
    cost = np.empty((len(cuts), len(P)))
    for l, p in enumerate(P):                 # equal-sign count = a - popcount(sigma XOR sigma o P)
        cost[:, l] = (a - POP[cuts ^ permuted(cuts, p)]) / a
    n = len(cuts); c = np.zeros(n + 1); c[-1] = 1
    res = linprog(c, A_ub=np.hstack([cost.T, -np.ones((len(P), 1))]), b_ub=np.zeros(len(P)),
                  A_eq=np.hstack([np.ones((1, n)), [[0]]]), b_eq=[1], bounds=[(0, None)] * n + [(None, None)], method='highs')
    assert res.status == 0
    w = -res.ineqlin.marginals; w = w / w.sum()                 # dual = optimal loop mixture
    K = np.zeros((a, a))
    for wl, p in zip(w, P): K[np.arange(a), p] += wl
    return res.fun, len(P), K
def tensor_bound(K, a=A):
    V = K - np.full((a, a), 1.0 / a); nrm = np.linalg.norm(V, 2)
    if nrm >= 1 - 1e-12: return 0.0
    W = np.kron(V, V)
    beta = max(-np.linalg.eigvalsh((V + V.T) / 2).min(), -np.linalg.eigvalsh((W + W.T) / 2).min(), nrm ** 3, 0.0)
    return (1 - beta) / 2
def complete(b):
    vs = list(vertices(b))
    for v in range(49):
        if v not in vs and all(not confusable(v, w) for w in vs): vs.append(v)
    return sum(1 << v for v in set(vs))
if __name__ == '__main__':
    # validation on the file's toy: 3 labels, loops = three transpositions, Gamma* = (5/3)/3
    toy = {(1, 0, 2), (2, 1, 0), (0, 2, 1)}               # the file's toy: three transpositions on 3 labels
    g, _, _ = gamma_star(toy, a=3, cuts=np.array([c << 1 for c in range(4)], dtype=np.int64))
    print(f"toy check: Gamma* = {g:.6f} (file: (5/3)/3 = {5/9:.6f})")
    path = '/home/callard/shannon/search/upper/c7_cube_33_orbits.txt'
    orbits = {int(f[0]): [int(w, 16) for w in f[3:]] for line in open(path).read().splitlines()
              if line and not line.startswith('#') for f in [line.split()]}
    lim = int(sys.argv[1]) if len(sys.argv) > 1 else len(orbits)
    comp = len(sys.argv) > 2 and sys.argv[2] == 'complete'
    t0 = time.time(); vals = []; tb = []; best = (-1, None); maxloops = 0
    for oid in sorted(orbits)[:lim]:
        for axis in range(3):
            bags = raw_bags(orbits[oid], axis)
            if comp: bags = [complete(b) for b in bags]
            for s in range(7):
                g, L, K = gamma_star(loop_permutations(bags[s:] + bags[:s]))
                maxloops = max(maxloops, L); vals.append(g); tb.append(tensor_bound(K))
                if g > best[0]: best = (g, (oid, axis, s, L))
    v = np.array(vals)
    print(f"complete={comp} orbits {lim} atlases {len(v)} time {time.time()-t0:.1f}s max_loops {maxloops}")
    t = np.array(tb)
    print(f"tensor-stable bound of the LP-optimal mixture: max {t.max():.4f}, median {np.median(t):.4f}, > 0.3647: {(t > 0.3647).sum()}")
    print(f"max Gamma* {v.max():.4f} at {best[1]};  median {np.median(v):.4f};  > 0.3647: {(v > 0.3647 + 1e-9).sum()};  = 0.4: {(np.abs(v-0.4)<1e-9).sum()}")
