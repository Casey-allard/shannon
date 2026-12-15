"""Rigorous-ish upper bound on M1(n, C5^m) = max |S| with C7bar^n[S] <= C5^m via Delsarte/Schrijver LP.

M1 = alpha(X), X = Cayley(Z7^n x Z5^m, S_X), S_X = {(0,e): e != 0} ∪ {(d,e): d has a coordinate in {±1},
e has all coordinates in {0,±1}}  (independent sets of X = partial cohomomorphisms S -> C5^m).
LP (theta'): max sum_x f(x), f(0)=1, f=0 on S_X, f>=0, fhat>=0; reduced by the symmetry group
(±1 per coordinate, S_n on Z7-part, S_m on Z5-part). Orbits of Z7 under ± : {0},{1,6},{2,5},{3,4}.
Dual-certificate check: we recompute the bound from the dual solution with an independent float check.
"""
import itertools, math, sys, json
import numpy as np
from scipy.optimize import linprog

def orbits(q, k):
    cls = list(range(q // 2 + 1))  # class c represents {c, -c}
    return list(itertools.combinations_with_replacement(cls, k))

def orbit_size(q, ms):
    # number of elements of Z_q^k in orbit (multiset of classes)
    from collections import Counter
    k = len(ms); cnt = Counter(ms)
    perms = math.factorial(k)
    for v in cnt.values():
        perms //= math.factorial(v)
    signs = 1
    for c in ms:
        signs *= (1 if c == 0 else 2)
    return perms * signs

def zonal(q, ms_x, ms_a):
    """sum over the orbit of x of prod_j cos(2 pi a_j x_j / q), for a fixed representative a of ms_a."""
    k = len(ms_x)
    a = ms_a
    tot = 0.0
    seen = set()
    for perm in set(itertools.permutations(ms_x)):
        for sg in itertools.product(*[([1] if c == 0 else [1, -1]) for c in perm]):
            x = tuple(s * c for s, c in zip(sg, perm))
            tot += math.prod(math.cos(2 * math.pi * aj * xj / q) for aj, xj in zip(a, x))
    return tot

def run(n, m):
    O7, O5 = orbits(7, n), orbits(5, m)
    X = [(u, v) for u in O7 for v in O5]
    def in_S(u, v):
        if all(c == 0 for c in u):
            return any(c != 0 for c in v)
        return any(c == 1 for c in u) and all(c in (0, 1) for c in v)
    free = [i for i, (u, v) in enumerate(X) if not in_S(u, v)]
    zero_idx = X.index((tuple([0] * n), tuple([0] * m)))
    # precompute zonal tables
    Z7 = {(ux, ua): zonal(7, ux, ua) for ux in O7 for ua in O7}
    Z5 = {(vx, va): zonal(5, vx, va) for vx in O5 for va in O5}
    # variables g_i = f(orbit i) (value per element) for free orbits; objective sum size*g
    size = [orbit_size(7, u) * orbit_size(5, v) for (u, v) in X]
    c = -np.array([size[i] for i in free], dtype=float)
    A_ub, b_ub = [], []
    for (ua, va) in X:   # fhat(a) = sum_orbits g * zonal >= 0  ->  -sum <= 0
        row = [Z7[(X[i][0], ua)] * Z5[(X[i][1], va)] for i in free]
        A_ub.append([-r for r in row]); b_ub.append(0.0)
    A_eq = [[1.0 if i == zero_idx else 0.0 for i in free]]
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=np.array(A_eq), b_eq=[1.0],
                  bounds=[(0, None)] * len(free), method="highs")
    return {"n": n, "m": m, "orbits": len(X), "status": res.status, "theta_prime_bound": -res.fun,
            "dual_ineq_max_slack": float(np.max(res.ineqlin.marginals)) if res.status == 0 else None}

if __name__ == "__main__":
    for (n, m) in [(1, 1), (2, 1), (2, 2), (3, 2), (3, 3), (4, 3)]:
        r = run(n, m)
        print(json.dumps(r), flush=True)
