#!/usr/bin/env python3
r"""Phase 8: LP sampling of extreme points of P_n = ker R_n cap Delta.

P_n = {p>=0, sum p=1, hat p(xi)=0 for xi in B^n\{0}},
B={0,+-1,+-2}.  Real equality constraint matrix A has 1+(5^n-1) rows.
Vertices have support S with the characters B^n restricted to S linearly
independent (|S|<=5^n) and positive weights solving A_S p_S=b.
Sampling uses HiGHS linprog on random objectives; n=1 and n=2,3 exploratory.
"""
import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
P = 7


def constraints(n):
    N = 7 ** n
    pts = list(itertools.product(range(P), repeat=n))
    B = [0, 1, 2, 5, 6]
    rows = [np.ones(N)]
    b = [1.0]
    seen = set()
    for xi in itertools.product(B, repeat=n):
        if all(z == 0 for z in xi):
            continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen:
            continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(n)) / P for x in pts])
        rows.append(np.cos(ang)); b.append(0.0)
        rows.append(np.sin(ang)); b.append(0.0)
    return np.array(rows), np.array(b), pts


def entropy(p):
    nz = p[p > 1e-15]
    return float(-np.sum(nz * np.log(nz)))


def sample(n, count, seed):
    A, b, pts = constraints(n)
    N = len(pts)
    rng = np.random.default_rng(seed)
    verts = {}
    bestH, bestp, bestsup = 1e9, None, None
    minsupp = N + 1
    t0 = time.time()
    for it in range(count):
        c = rng.normal(size=N)
        res = linprog(c, A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
        if not res.success:
            continue
        p = res.x
        supp = tuple(np.nonzero(p > 1e-8)[0])
        key = supp
        if key not in verts:
            verts[key] = p
            H = entropy(p)
            if len(supp) < minsupp:
                minsupp = len(supp)
            if H < bestH:
                bestH, bestp, bestsup = H, p.copy(), supp
    # constraint residual for best
    resnorm = float(np.max(np.abs(A @ bestp - b)))
    return dict(n=n, count=count, distinct_supports=len(verts),
                seconds=round(time.time() - t0, 2),
                min_support_size=len(bestsup) if bestsup is not None else None,
                sampled_min_support=len(bestsup) if bestsup is not None else None,
                best_H=bestH, best_H_over_n=bestH / n,
                floor_H=(2.0 * n / 3.0) * math.log(7),
                floor_H_over_n=(2.0 / 3.0) * math.log(7),
                best_support_size=len(bestsup) if bestsup is not None else None,
                best_max_weight=float(bestp.max()) if bestp is not None else None,
                best_support=list(map(int, bestsup)) if bestsup is not None else None,
                best_p=[float(x) for x in bestp] if n <= 2 else None,
                residual_max=resnorm,
                environment='random Gaussian objectives; sample only, not exhaustive')


def hyperplane_n3():
    n = 3
    A, b, pts = constraints(n)
    p = np.zeros(len(pts))
    for i, x in enumerate(pts):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0:
            p[i] = 1.0 / 49.0
    H = entropy(p)
    return dict(H=H, H_over_n=H / n, support=49, residual=float(np.max(np.abs(A @ p - b))),
                floor_H=(2.0 * n / 3.0) * math.log(7),
                exact_floor_equality=abs(H - 2 * math.log(7)) < 1e-12)


def main():
    out = {'definitions': {'B': [0, 1, 2, 5, 6], 'P_n': 'p>=0, sum p=1, Fourier zeros on B^n minus 0'},
           'exact_vertex_characterization': 'support S has |S|<=5^n and characters B^n restricted to S linearly independent (rank |S|), p_S positive solution of A_S p_S=b',
           'n1': sample(1, 500, 0),
           'n2': sample(2, 1500, 7),
           'n3_random': sample(3, 30, 0),
           'n3_hyperplane': hyperplane_n3()}
    # product calibration using n1 extreme sample
    out['structured_checks'] = {
        'uniform_full_n2_H': math.log(49), 'uniform_full_n3_H': math.log(343),
        'product_two_n1_extremes_H': 2 * out['n1']['best_H'],
        'product_three_n1_extremes_H': 3 * out['n1']['best_H'],
        'note': 'uniform full is not extreme for n>=2; product P1 extremes are extreme in P_n with support 5^n and higher entropy'
    }
    with open(os.path.join(OUT, '01_face_sampling.json'), 'w') as f:
        json.dump(out, f, indent=2)
    for k in ['n1', 'n2', 'n3_random']:
        r = out[k]
        print(k, 'distinct', r['distinct_supports'], 'bestH', r['best_H'], 'floor', r['floor_H'],
              'supp', r['best_support_size'], 'time', r['seconds'], flush=True)
    print('n3_hyperplane', out['n3_hyperplane'])


if __name__ == '__main__':
    main()
