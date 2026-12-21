#!/usr/bin/env python3
"""Phase 10: entropy lower bound for P_2 from the LP max-atom bound.

If p is any probability with max_i p_i <= m, the minimum possible Shannon
entropy is attained by putting k=floor(1/m) atoms at m and the remainder r=1-km
on one further atom: H >= -k m ln m - r ln r (convexity/Karamata fill).
For P_2, HiGHS LP max p_i gives m=M1=0.0908519722822264.
"""
import itertools
import json
import math
import os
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
    c = np.zeros(N); c[idx[(0, 0)]] = -1.0
    res = linprog(c, A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
    m = float(-res.fun)
    k = int(math.floor(1.0 / m))
    r = 1.0 - k * m
    Hmin = -k * m * math.log(m) - (r * math.log(r) if r > 0 else 0.0)
    th = 7.0 / (1.0 + 2.0 * (1.0 / (2.0 * math.cos(math.pi / 7.0))))
    Ln = 2.0 * math.log(th)
    out = {
        'max_atom_M1_LP': m,
        'LP_status': str(res.status), 'LP_message': str(res.message),
        'fill_k': k, 'fill_remainder': r,
        'entropy_lower_bound_from_max_atom': Hmin,
        'L_n_2ln_theta': Ln,
        'margin_over_L_n': Hmin - Ln,
        'seventeen_sixteenths_Ln': (17.0 / 16.0) * Ln,
        'proves_H_ge_L_n': bool(Hmin >= Ln),
        'proves_H_ge_17over16_Ln': bool(Hmin >= (17.0 / 16.0) * Ln),
        'sampled_min_H_phase8_9': 2.8465342631413293,
        'target_renyi2_collision': 7.0 ** (-4.0 / 3.0),
        'sampled_max_collision': 0.06317315630984954,
        'verdict': 'H>=L_n=2.398523775 proved up to LP numeric tolerance (Hmin=2.401648939); '
                   '(17/16)L_n=2.548431511 NOT reached by this crude bound; '
                   'collision/Renyi-2 bound still open, no counterexample.'
    }
    with open(os.path.join(OUT, '01_entropy_floor.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
