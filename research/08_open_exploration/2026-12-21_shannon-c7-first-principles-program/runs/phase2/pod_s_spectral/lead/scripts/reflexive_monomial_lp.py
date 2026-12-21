#!/usr/bin/env python3
"""LP over multiplicative monomials of reflexive homomorphism densities.

f(G) = prod_F t(F, G^refl)^{e_F}, t(F,G^refl)=hom(F,G^refl)/n^{|V(F)|}.
Exactly multiplicative under strong product because (I+A_{G boxtimes H})=(I+A_G) tensor (I+A_H).

Constraints (validity on testbed): sum_F e_F log t(F,G) >= log alpha(G)
Edgeless family Kbar_n: t(F,Kbar_n)=n^{c(F)-|V(F)|}=n^{-d_F}, so
   -sum_F e_F d_F >= 1.
Objective: minimize log f(C7)=sum_F e_F log t(F,C7)  (want < log theta).
"""
import itertools, json, math, sys
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds


def cycle(n):
    A = np.zeros((n, n))
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def path(n):
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complete(n):
    return np.ones((n, n)) - np.eye(n)


def edgeless(n):
    return np.zeros((n, n))


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(np.eye(n) + A, np.eye(m) + B) - np.eye(n * m)
    return M


def petersen():
    V = list(itertools.combinations(range(5), 2))
    n = len(V)
    A = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j and not (set(V[i]) & set(V[j])):
                A[i, j] = 1
    return A


def g27():
    # SRG(27,10,1,5) = complement of Schlafli, built from 27 lines as in calibration_suite
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    def meet(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return True
        if tu == "b" and tv == "b":
            return True
        if tu == "c" and tv == "c":
            return bool(set(u[1:]) & set(v[1:]))
        if tu == "a" and tv == "b":
            u, v = v, u; tu, tv = tv, tu
        if tu == "b" and tv == "a":
            return u[1] in v[1:]
        if tu == "b" and tv == "c":
            return u[1] not in v[1:]
        if tu == "c" and tv == "b":
            return v[1] not in u[1:]
        if tu == "a" and tv == "c":
            return False
        if tu == "c" and tv == "a":
            return False
        return False
    # "meet" true means intersect -> adjacency in Schlafli; G27 is complement of Schlafli
    # simpler: use standard SRG construction from phase0 graphs.py if uncertain. We'll build Schlafli intersect and complement.
    n = 27
    S = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if meet(verts[i], verts[j]):
                S[i, j] = S[j, i] = 1
    A = 1 - S - np.eye(n)
    return A


# F list: name, |V(F)|, connected components c, function hom(F, M) with M=I+A_G (numpy matrix)
def hom_F(Fname, M):
    n = M.shape[0]
    d = M.sum(axis=1)
    if Fname == 'K2':
        return float(M.sum())
    if Fname == 'P3':
        return float(np.ones(n) @ M @ M @ np.ones(n))
    if Fname == 'K3':
        return float(np.trace(M @ M @ M))
    if Fname == 'P4':
        return float(np.ones(n) @ M @ M @ M @ np.ones(n))
    if Fname == 'K1,3':
        return float(np.sum(d ** 3))
    if Fname == 'C4':
        return float(np.trace(M @ M @ M @ M))
    if Fname == 'P5':
        return float(np.ones(n) @ M @ M @ M @ M @ np.ones(n))
    if Fname == 'C5':
        return float(np.trace(np.linalg.matrix_power(M, 5)))
    if Fname == 'K1,4':
        return float(np.sum(d ** 4))
    raise ValueError(Fname)


# (name, |V|, #components) for connected F, c=1, d=|V|-1
FS = [('K2', 2, 1), ('P3', 3, 1), ('K3', 3, 1), ('P4', 4, 1),
      ('K1,3', 4, 1), ('C4', 4, 1), ('P5', 5, 1), ('C5', 5, 1), ('K1,4', 5, 1)]
# note K1,3 vs P4 have same |V|,c so same edgeless growth; distinct densities.
DS = {name: k - c for name, k, c in FS}

def alpha_bruteforce(A, limit=22):
    n = A.shape[0]
    if n > limit:
        return None
    best = 0
    # simple recursive branch and bound
    adj = [int(sum((1 << j) for j in range(n) if A[i, j])) for i in range(n)]
    def rec(cands, size):
        nonlocal best
        if size + cands.bit_count() <= best:
            return
        if cands == 0:
            best = max(best, size); return
        v = (cands & -cands).bit_length() - 1
        rec(cands & ~(1 << v) & ~adj[v], size + 1)
        rec(cands & ~(1 << v), size)
    rec((1 << n) - 1, 0)
    return best


def main():
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    graphs = {}
    # named graphs with exact alpha
    graphs['C5'] = (cycle(5), 2)
    graphs['C7'] = (cycle(7), 3)
    graphs['C5sq'] = (strong_product(cycle(5), cycle(5)), 5)
    graphs['C7sq'] = (strong_product(cycle(7), cycle(7)), 10)
    graphs['C5xC7'] = (strong_product(cycle(5), cycle(7)), 7)
    graphs['Petersen'] = (petersen(), 4)
    # lead g27 construction invalid; excluded until verified
    for n in range(3, 9):
        graphs[f'P{n}'] = (path(n), (n + 1) // 2)
    for n in range(4, 10):
        graphs[f'C{n}'] = (cycle(n), n // 2)
    # add complete bipartite K_{2,m}, alpha=m
    for m in [2, 3, 4, 5]:
        A = np.zeros((2 + m, 2 + m))
        A[:2, 2:] = 1; A[2:, :2] = 1
        graphs[f'K2,{m}'] = (A, m)
    # check G27 alpha
    # for name,A,a in list(graphs.items()):
    #     ab = alpha_bruteforce(A) if A.shape[0]<=22 else None

    rows = []
    for name, (A, a) in graphs.items():
        M = np.eye(A.shape[0]) + A
        n = A.shape[0]
        row = []
        for (F, k, c) in FS:
            hom = hom_F(F, M)
            t = hom / (n ** k)
            row.append(t)
        rows.append((name, a, row))

    # LP variables e_F free; constraints:
    # for each graph: sum e_F log t_F(G) >= log alpha(G)
    # edgeless: -sum e_F DS[F] >= 1
    nvar = len(FS)
    A_ub = []
    b_ub = []
    for name, a, row in rows:
        A_ub.append([-math.log(t) for t in row])  # -sum e log t <= -log alpha
        b_ub.append(-math.log(a))
    # edgeless constraint: -sum e_F d_F >= 1  -> sum e_F d_F <= -1
    A_ub.append([DS[F] for F, k, c in FS])
    b_ub.append(-1.0)
    # objective: minimize log f(C7)=sum e_F log t_F(C7)
    rowC7 = [r for (name, a, r) in rows if name == 'C7'][0]
    c_obj = [math.log(t) for t in rowC7]
    res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(None, None)] * nvar, method='highs')
    duals = None
    try:
        duals = [float(x) for x in res.ineqlin.marginals]
    except Exception:
        pass
    out = {'theta': theta, 'F_list': [F for F, k, c in FS],
           'graphs': [name for name, a, r in rows],
           'dual_inequality_marginals': duals,
           'dual_constraint_labels': [name for name, a, r in rows] + ['edgeless'],
           'lp_success': bool(res.success), 'lp_status': res.message,
           'e': None if res.x is None else [float(v) for v in res.x],
           'obj_log_f_C7': None if res.fun is None else float(res.fun)}
    if res.success:
        out['f_C7_at_minimizer'] = float(math.exp(res.fun))
        out['validity_margins_at_minimizer'] = {}
        for name, a, row in rows:
            val = math.exp(sum(e * math.log(t) for e, t in zip(res.x, row)))
            out['validity_margins_at_minimizer'][name] = {'f': val, 'alpha': a, 'margin_f_minus_alpha': val - a}
        out['edgeless_exponent'] = -sum(e * DS[F] for e, (F, k, c) in zip(res.x, FS))
    # Also individual monomial candidates with simple exponents: e_K2 = -1, etc.
    singles = {}
    for idx, (F, k, c) in enumerate(FS):
        e = [0.0] * nvar; e[idx] = -1.0
        vals = {}
        for name, a, row in rows:
            vals[name] = math.exp(e[idx] * math.log(row[idx]))
        singles[F] = {'exponents': e, 'f_C7': vals.get('C7'), 'edgeless_exponent': DS[F],
                      'min_margin': min(vals[name] - a for name, a, row in rows),
                      'margins': {name: vals[name] - a for name, a, row in rows}}
    out['single_negative_exponents'] = singles
    with open('outputs/reflexive_monomial_lp.json', 'w') as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: out[k] for k in out if k not in ('validity_margins_at_minimizer', 'single_negative_exponents')}, indent=1))
    if res.success:
        print('minimizer e:', out['e'])
        print('f(C7):', out['f_C7_at_minimizer'], 'theta', theta)
        print('min validity margin:', min(v['margin_f_minus_alpha'] for v in out['validity_margins_at_minimizer'].values()))


if __name__ == '__main__':
    main()
