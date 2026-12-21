#!/usr/bin/env python3
"""Phase 8: Rényi-2 / structured-mixture checks and n=2 pair-mass majorization attempt."""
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
    with open(os.path.join(OUT, '01_face_sampling.json')) as f:
        sampling = json.load(f)
    # n=2 pair-mass LPs
    n = 2
    A, b, pts = constraints(n)
    N = len(pts)
    idx = {x: i for i, x in enumerate(pts)}

    def lp_mass(T):
        c = np.zeros(N); c[T] = -1.0
        r = linprog(c, A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
        return float(-r.fun)

    M1 = lp_mass([idx[(0, 0)]])
    M2 = 0.0; arg = None
    for x in itertools.product(range(P), repeat=2):
        if x == (0, 0):
            continue
        val = lp_mass([idx[(0, 0)], idx[x]])
        if val > M2:
            M2, arg = val, x
    # majorization bound using top1, top2 constraints only
    bestF = 0.0; bestw = None
    for w1 in np.linspace(M2 / 2.0, M1, 20001):
        w2 = M2 - w1
        R = 1.0 - M2
        q = int(math.floor(R / w2)); r = R - q * w2
        F = w1 * w1 + w2 * w2 + q * w2 * w2 + r * r
        if F > bestF:
            bestF, bestw = float(F), float(w1)
    p1 = np.array(sampling['n1']['best_p'])
    p2 = np.array(sampling['n2']['best_p'])
    # n3 structured: hyperplane support49, coset mixtures
    hyper_norm2 = 1.0 / 49.0
    # coset mixture weights illustration (uniform on 7 cosets => full uniform)
    w_uniform = np.ones(7) / 7.0
    mix_norm2_uniform = (1.0 / 49.0) * float(np.sum(w_uniform ** 2))
    mix_entropy_uniform = math.log(49.0) + float(-np.sum(w_uniform * np.log(w_uniform)))
    # sample a few Dirichlet coset mixtures
    rng = np.random.default_rng(0)
    mins_norm = 1e9; maxs_norm = 0; min_ent = 1e9
    for _ in range(200):
        w = rng.dirichlet(np.ones(7))
        norm2 = (1.0 / 49.0) * float(np.sum(w ** 2))
        ent = math.log(49.0) + float(-np.sum(w * np.log(w)))
        mins_norm = min(mins_norm, norm2); maxs_norm = max(maxs_norm, norm2); min_ent = min(min_ent, ent)
    out = {
        'renyi2_targets': {
            'n2_target_7^{-4/3}': 7.0 ** (-4.0 / 3.0),
            'n2_sampled_best_norm2': float(p2 @ p2),
            'n2_sampled_best_H': sampling['n2']['best_H'],
            'n1_target_7^{-2/3}': 7.0 ** (-2.0 / 3.0),
            'n1_sampled_best_norm2': float(p1 @ p1),
            'n3_target_7^{-2}': 7.0 ** (-2.0),
            'n3_hyperplane_norm2': hyper_norm2,
        },
        'n2_pair_mass_majorization_attempt': {
            'M1_max_atom': M1, 'M2_max_pair_sum': M2, 'argmax_pair': list(arg),
            'majorization_upper_bound_norm2': bestF, 'at_w1': bestw,
            'conclusion': 'top1+top2 constraints alone give bound 0.09080 > target 0.07468; insufficient. Need higher-order constraints or exhaustive vertex enumeration.'
        },
        'n3_structured': {
            'hyperplane_support49_H': math.log(49.0), 'hyperplane_norm2': hyper_norm2,
            'hyperplane_equality_renyi2': abs(hyper_norm2 - 7.0 ** (-2.0)) < 1e-15,
            'coset_mixtures_formula': 'norm2=(1/49)*sum w_c^2 <= 1/49; H=ln49+H(w) >= ln49',
            'coset_mixtures_200_dirichlet_min_norm2': mins_norm,
            'coset_mixtures_200_dirichlet_max_norm2': maxs_norm,
            'coset_mixtures_200_dirichlet_min_H': min_ent,
            'uniform_7cosets_norm2': mix_norm2_uniform, 'uniform_7cosets_H': mix_entropy_uniform,
            'product_n2best_x_n1best_norm2': float((p2 @ p2) * (p1 @ p1)),
            'product_n2best_x_n1best_H': sampling['n2']['best_H'] + sampling['n1']['best_H'],
            'conclusion': 'no n3 structured nonuniform mixture beat hyperplane norm2=1/49 or entropy=2ln7; mixtures of cosets only decrease norm2 and increase entropy.'
        },
    }
    with open(os.path.join(OUT, '02_renyi2_checks.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
