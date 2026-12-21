#!/usr/bin/env python3
"""Phase 9: relaxation upper bounds for n=2 collision norm ||p||^2 on P_2.

Records:
 * level-1 moment SDP bound (computed earlier in this phase): 0.0908520328 (SCS optimal)
 * positive-definite autocorrelation LP bound: max r(0) over r in P_2, hat r>=0
 * top1/top2 majorization bound from Phase 8
 * sampled best H/norm from Phase 8 LP vertices
"""
import itertools
import json
import math
import os
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
P = 7


def constraints(n):
    N = 7 ** n
    pts = list(itertools.product(range(P), repeat=n))
    B = [0, 1, 2, 5, 6]
    rows = [np.ones(N)]; b = [1.0]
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


def main():
    A, b, pts = constraints(2)
    N = 49
    idx = {p: i for i, p in enumerate(pts)}
    # PD autocorrelation LP: r>=0, r symmetric, r in P2, hat r>=0; maximize r(0)
    C = []; d = []
    for i in range(N):
        row = np.zeros(N); row[i] = -1; C.append(row); d.append(0.0)
    for xi in itertools.product(range(P), repeat=2):
        if xi == (0, 0):
            continue
        row = np.array([-math.cos(2 * math.pi * sum(xi[k] * pts[j][k] for k in range(2)) / P)
                        for j in range(N)])
        C.append(row); d.append(0.0)
    for i, pt in enumerate(pts):
        neg = tuple((-z) % P for z in pt)
        if i < idx[neg]:
            row = np.zeros(N); row[i] = 1; row[idx[neg]] = -1
            C.append(row); d.append(0.0)
    c = np.zeros(N); c[idx[(0, 0)]] = -1
    res = linprog(c, A_eq=A, b_eq=b, A_ub=np.array(C), b_ub=np.array(d),
                  bounds=[(0, None)] * N, method='highs')
    pd_bound = float(-res.fun)
    # pair/majorization from phase8 recorded LP values
    M1 = 0.0908519722822264
    M2 = 0.18170394456445702
    bestF = 0.0
    for w1 in np.linspace(M2 / 2, M1, 20001):
        w2 = M2 - w1
        R = 1 - M2
        q = int(math.floor(R / w2)); r = R - q * w2
        F = w1 * w1 + w2 * w2 + q * w2 * w2 + r * r
        bestF = max(bestF, float(F))
    out = {
        'target_renyi2_7^-4/3': 7.0 ** (-4.0 / 3.0),
        'entropy_floor_4/3_ln7': (4.0 / 3.0) * math.log(7),
        'sampled_best_phase8': {
            'min_H': 2.8465342631413293, 'max_norm2': 0.06317315630984954,
            'support_of_best_H_vertex': 21, 'distinct_sampled_vertices': 1500},
        'attempted_upper_bounds': {
            'level1_moment_SDP_bound_SCS': 0.09085203283897389,
            'positive_definite_autocorrelation_LP_bound': pd_bound,
            'pd_autocorr_LP_success': bool(res.success),
            'pair_majorization_bound': bestF,
            'max_atom_M1': M1, 'max_pair_mass_M2': M2,
            'all_above_target': bool(min(0.09085203283897389, pd_bound, bestF) > 7.0 ** (-4.0 / 3.0)),
            'note': 'all three relaxations give ~0.0908 > target 0.07468; insufficient to certify Rényi-2 bound.'
        },
        'exact_global_status': {
            'n2_max_norm2_certified': None, 'n2_min_H_certified': None,
            'q_hull_attempt': 'halfspace intersection in dim24 with49 facets started but did not complete; no vertex list produced',
            'sampled_vertices': '>=1500 distinct; supports sizes21-25 observed (best H vertex support21)',
            'best_norm2_equals_target': False,
            'counterexample_found': False
        }
    }
    with open(os.path.join(OUT, '01_n2_global.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
