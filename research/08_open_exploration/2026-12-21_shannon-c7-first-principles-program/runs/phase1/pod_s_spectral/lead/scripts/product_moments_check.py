#!/usr/bin/env python3
"""Numerical check of the product pseudo-distribution construction proving
rho_2(G boxtimes H) >= rho_2(G) rho_2(H) (supermultiplicativity).

For optimal moment vectors mu (G), nu (H) from the level-2 Lasserre SDP, define on
G boxtimes H: rho(S) = mu(pi_G(S)) * nu(pi_H(S)), with value 0 if the projection is
not independent (mu of an edge-containing subset is 0).  The moment matrix
(M_rho)_{S,T} = rho(S union T) = <g_{piG(S)}, g_{piG(T)}> * <h_{piH(S)}, h_{piH(T)}>
is a Gram matrix, hence PSD.  This script verifies PSD numerically and that the
objective factorizes.
"""
import itertools, json, sys
import numpy as np
sys.path.insert(0, 'scripts')
from rho2_sdp import rho2 as r2, cycle, path, strong_product, edges_of, independent_subsets
from rho2_fast import rho2 as rfast


def get_mu(A):
    info = r2(A, return_solution=True)
    mu = {}
    for k, val in info['mu'].items():
        U = tuple(int(x) for x in k.strip('()').replace(' ', '').split(',') if x != '')
        mu[U] = val
    return info['value'], mu


def mu_of(U, mu, e):
    U = tuple(sorted(set(U)))
    if not U:
        return 1.0
    for a, b in itertools.combinations(U, 2):
        if (a, b) in e or (b, a) in e:
            return 0.0
    return mu.get(U, 0.0)


def product_M(A, B, muA, muB):
    n, m = len(A), len(B)
    C = strong_product(A, B)
    es = set(map(tuple, edges_of(C)))
    eA = set(map(tuple, edges_of(A)))
    eB = set(map(tuple, edges_of(B)))
    le2 = independent_subsets(n * m, list(es), 2)
    le4 = independent_subsets(n * m, list(es), 4)
    muC = {}
    for U in le4:
        if not U:
            muC[U] = 1.0
            continue
        cells = [divmod(u, m) for u in U]
        pA = tuple(sorted(set(c[0] for c in cells)))
        pB = tuple(sorted(set(c[1] for c in cells)))
        muC[U] = mu_of(pA, muA, eA) * mu_of(pB, muB, eB)
    Bn = len(le2)
    M = np.zeros((Bn, Bn))
    for i in range(Bn):
        for j in range(Bn):
            U = tuple(sorted(set(le2[i]) | set(le2[j])))
            M[i, j] = muC.get(U, 0.0)
    # product objective from single-cell moments
    obj_prod = 0.0
    for u in range(n):
        for v in range(m):
            cell = u * m + v
            obj_prod += muC.get((cell,), 0.0)
    return M, obj_prod


def main():
    P3 = path(3); P4 = path(4); C5 = cycle(5)
    pairs = [('P3', P3, 'P4', P4), ('P4', P4, 'P4', P4), ('C5', C5, 'P3', P3)]
    out = {}
    for nameA, A, nameB, B in pairs:
        vA, muA = get_mu(A)
        vB, muB = get_mu(B)
        M, obj = product_M(A, B, muA, muB)
        ev = np.linalg.eigvalsh(0.5 * (M + M.T))
        info = rfast(strong_product(A, B), 'CLARABEL')
        row = {'rhoA': vA, 'rhoB': vB, 'product': vA * vB,
               'product_objective': obj, 'moment_matrix_basis': int(M.shape[0]),
               'min_eig': float(ev[0]), 'max_eig': float(ev[-1]),
               'rho2_product_sdp': info['value']}
        out[f'{nameA}x{nameB}'] = row
        print(nameA, nameB, row, flush=True)
    # exact sandwich for C5^2: alpha=5, theta=5 => rho_2(C5^2)=5 > 4 = rho_2(C5)^2
    out['C5sq_exact_sandwich'] = {
        'alpha_C5sq': 5, 'theta_C5sq': 5.0,
        'rho2_C5': 2.0, 'rho2_C5sq': 5.0,
        'ratio': 1.25,
        'note': '5 = alpha(C5^2) <= rho_2(C5^2) <= theta(C5^2) = theta(C5)^2 = 5; rho_2(C5)=alpha(C5)=2 (Lasserre level>=alpha is exact).'}
    with open('outputs/products_supermult.json', 'w') as fh:
        json.dump(out, fh, indent=1)


if __name__ == '__main__':
    main()
