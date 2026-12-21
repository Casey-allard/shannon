#!/usr/bin/env python3
"""
wtheta_lib.py -- vertex-weighted Lovasz theta via orthonormal representations.

Definition used (equivalent to the weighted theta body of Lovasz):
    theta_w(G) = inf over orthonormal representations (u_a) of G
                 (u_a unit, u_a.u_b = 0 whenever a != b are NON-adjacent)
                 and unit handle c
                 of max_a  w_a / (c.u_a)^2.

For any independent set S of G:
    sum_{a in S} w_a <= theta_w(G),
because {u_a : a in S} are pairwise orthogonal and
sum_{a in S} (c.u_a)^2 <= ||c||^2 = 1.

Computationally, t is feasible iff there exist vectors u_a, c (||c||=1) with
Gram matrix G_ab = u_a.u_b (diagonal 1, zeros on non-adjacent distinct pairs),
z_a = c.u_a, augmented Gram [[G,z],[z^T,1]] >= 0, and z_a >= sqrt(w_a/t).
Feasibility is an SDP; theta_w is found by bisection on t.
"""
import numpy as np


def wtheta(adj, w, iters=30, tol=1e-7):
    """adj: s x s bool symmetric, False diagonal; w: positive weights."""
    import cvxpy as cp
    import warnings
    s = len(w)
    w = np.asarray(w, dtype=float)
    lo = float(max(w))
    hi = float(sum(w))
    nz = [(i, j) for i in range(s) for j in range(i + 1, s) if not adj[i][j]]

    def feasible(t):
        G = cp.Variable((s, s), symmetric=True)
        z = cp.Variable(s)
        r = cp.Variable()
        cons = [G >> 0, cp.diag(G) == 1]
        for (i, j) in nz:
            cons.append(G[i, j] == 0)
        M = cp.bmat([[G, z[:, None]], [z[None, :], np.ones((1, 1))]])
        cons.append(M >> 0)
        b = np.sqrt(w / t)
        cons.append(z >= b + r)
        p = cp.Problem(cp.Maximize(r), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            p.solve(solver="CLARABEL")
        rv = r.value
        return rv is not None and rv >= -1e-7

    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if feasible(mid):
            hi = mid
        else:
            lo = mid
        if hi - lo < tol * max(1.0, hi):
            break
    # one final check at hi
    return {"theta_w_upper": hi, "theta_w_lower": lo, "width": hi - lo}
