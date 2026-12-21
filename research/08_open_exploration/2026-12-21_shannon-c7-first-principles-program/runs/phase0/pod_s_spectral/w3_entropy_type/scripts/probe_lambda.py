#!/usr/bin/env python3
"""Exploratory probe: Marton lambda(C5,P) via theta body and orthonormal reps."""
import numpy as np
import cvxpy as cp

C5_EDGES = [(i, (i + 1) % 5) for i in range(5)]
C5BAR_EDGES = [(i, (i + 2) % 5) for i in range(5)]


def theta_body_constraints(x, w, edges):
    """Build 6x6 Gram matrix Y with Y00=1, Y0,i+1=Yi+1,i+1=x_i,
    and Y_{i+1,j+1}=0 for edges, free sym variables w for nonedges."""
    M = cp.Variable((5, 5), symmetric=True)
    cons = [M[i, i] == x[i] for i in range(5)]
    edge_set = set()
    for (i, j) in edges:
        edge_set.add((min(i, j), max(i, j)))
    nonedges = [(i, j) for i in range(5) for j in range(i + 1, 5) if (i, j) not in edge_set]
    for (i, j) in nonedges:
        M[i, j] == w[(i, j)]
    for (i, j) in edges:
        M[i, j] == 0
    Y = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, 5), order='C')],
                 [cp.reshape(x, (5, 1), order='C'), M]])
    return Y, cons, nonedges


def max_x_logs(P, edges):
    x = cp.Variable(5, pos=True)
    nonedges = [(i, j) for i in range(5) for j in range(i + 1, 5)
                if (min(i, j), max(i, j)) not in set((min(a, b), max(a, b)) for a, b in edges)]
    w = {e: cp.Variable() for e in nonedges}
    M = cp.Variable((5, 5), symmetric=True)
    cons = [M[i, i] == x[i] for i in range(5)]
    es = set((min(a, b), max(a, b)) for a, b in edges)
    for (i, j) in nonedges:
        cons.append(M[i, j] == w[(i, j)])
    for (i, j) in es:
        cons.append(M[i, j] == 0)
    Y = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, 5), order='C')],
                 [cp.reshape(x, (5, 1), order='C'), M]])
    cons.append(Y >> 0)
    obj = cp.Maximize(cp.sum(cp.multiply(P, cp.log(x))))
    prob = cp.Problem(obj, cons)
    vals = {}
    for solver in [cp.CLARABEL, cp.SCS]:
        try:
            prob.solve(solver=solver, verbose=False)
            vals[solver] = (prob.value, np.array(x.value), prob.status)
        except Exception as ex:
            vals[solver] = ('ERR ' + str(ex), None, prob.status)
    return vals


def H(P):
    P = np.array(P, float)
    nz = P[P > 0]
    return float(-np.sum(nz * np.log(nz)))


if __name__ == '__main__':
    U = np.ones(5) / 5
    P2 = np.array([2, 1, 1, 1, 2], float) / 7
    pstar = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
    q = np.array([359, 19, 8, 8, 348], float)
    qtype = q / q.sum()
    print('q sum', q.sum())
    for name, P in [('U', U), ('P2', P2), ('pstar', pstar), ('q/742', qtype)]:
        print('===', name, 'P=', P, 'H=', H(P))
        for gname, edges in [('C5', C5_EDGES), ('C5bar', C5BAR_EDGES)]:
            vals = max_x_logs(P, edges)
            for solver, (val, xval, status) in vals.items():
                if xval is not None:
                    lam = H(P) + val
                    print(gname, solver, 'status', status, 'val', val, 'lambda', lam,
                          'x', np.round(xval, 10))
                else:
                    print(gname, solver, val, status)
