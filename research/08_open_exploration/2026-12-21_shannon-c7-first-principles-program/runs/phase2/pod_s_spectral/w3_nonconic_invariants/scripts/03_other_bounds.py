#!/usr/bin/env python3
"""Candidate 3 checks: Schrijver theta', fractional clique cover, rank closures.

All values are upper bounds on alpha; none is claimed as a Theta bound.
"""
import json
import math
import os
import sys
import warnings
import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
from eshlib import (vertices, cycle_power_adj, pair_orbit_info, diff_key,
                    theta_invariant)


def theta_prime_dense(adj, solver='CLARABEL'):
    n = adj.shape[0]
    x = cp.Variable(n)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.diag(X) == x]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                cons.append(X[i, j] == 0)
            else:
                cons.append(X[i, j] >= 0)
    M = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, n), order='C')],
                 [cp.reshape(x, (n, 1), order='C'), X]])
    cons.append(M >> 0)
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=getattr(cp, solver))
    return float(prob.value), str(prob.status)


def theta_prime_invariant(p, d):
    V = vertices(p, d); N = len(V)
    keys, info = pair_orbit_info(p, d)
    nonedge_keys = [k for k in keys if info[k] == 'nonedge']
    X_index = {key: 1 + i for i, key in enumerate(nonedge_keys)}
    M = 1 + len(nonedge_keys)
    z = cp.Variable(M)
    cons = [z[0] >= 0] + [z[i] >= 0 for i in range(1, M)]
    Xexpr = np.zeros((N, N), dtype=object)
    for i in range(N):
        for j in range(N):
            diff = tuple((V[j][t] - V[i][t]) % p for t in range(d))
            key = diff_key(diff, p)
            if info[key] == 'diag':
                Xexpr[i, j] = z[0]
            elif info[key] == 'edge':
                Xexpr[i, j] = 0.0
            else:
                Xexpr[i, j] = z[X_index[key]]
    xexpr = cp.Constant(np.ones(N)) * z[0]
    Mbig = cp.bmat([[np.array([[1.0]]), cp.reshape(xexpr, (1, N), order='C')],
                    [cp.reshape(xexpr, (N, 1), order='C'), cp.bmat(Xexpr)]])
    prob = cp.Problem(cp.Maximize(N * z[0]), [Mbig >> 0] + cons)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        prob.solve(solver=cp.CLARABEL)
    return float(prob.value), str(prob.status), [float(t) for t in np.array(z.value).ravel()]


def main():
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    out = {'theta_C7': theta}
    # small graphs
    small = {}
    for name, n, typ in [('C5', 5, 'cycle'), ('C7', 7, 'cycle'), ('C7bar', 7, 'c7bar')]:
        if typ == 'cycle':
            A = np.zeros((n, n), dtype=int)
            for i in range(n):
                A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
        else:
            A7 = np.zeros((7, 7), dtype=int)
            for i in range(7):
                A7[i, (i + 1) % 7] = A7[(i + 1) % 7, i] = 1
            A = 1 - A7 - np.eye(7, dtype=int)
        th, st = theta_prime_dense(A)
        small[name] = dict(theta_prime=th, status=st)
        print(name, 'theta_prime', th, st)
    out['small_theta_prime'] = small
    th7sq, st7sq, z = theta_prime_invariant(7, 2)
    th7sq0, st0, z0 = theta_invariant(7, 2)
    out['C7sq'] = dict(theta_prime=th7sq, status=st7sq, theta=th7sq0,
                       theta_status=st0, z_theta_prime=z, z_theta=z0)
    print('C7^2 theta_prime', th7sq, st7sq, 'theta', th7sq0, st0)
    # fractional clique cover of C7^n = 7^n / omega(C7^n) = (7/2)^n
    out['fractional_clique_cover'] = dict(
        formula='chi_bar_f(C7^n) = 7^n / omega(C7^n) = (7/2)^n',
        values={str(n): (7.0 / 2.0) ** n for n in range(1, 9)},
        roots={str(n): 3.5 for n in range(1, 9)},
        note='rate 3.5 > theta=3.317667; useless as sub-theta closure')
    # prior-art closure facts (not recomputed here)
    out['prior_art_rank_and_box'] = dict(
        theta_prime_record='theta\'=theta within 7e-10 on C5,C5bar,C7,C7bar,G27 (phase-0 w1)',
        anisotropic_orthogonal='xi_F>=minrank_F; asymptotic closure >= H_f(C7)=7/2 > theta (Pod A w4)',
        PSD_box='Phi_box=1+r_+: C7^2 <=sqrt(11), C7^4 <=147 (root 3.482>theta); R(C7) submultiplicativity open; no sub-theta all-n bound (Pod A)',
        fractional_Haemers='H_f^F(C7)=7/2 every field; > theta (record)',
        G_p_Schatten='G_p(C7)>=3.508 at p=.005 ... all >theta (Pod A Phase1)')
    with open(os.path.join(OUT, '03_other_bounds.json'), 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
