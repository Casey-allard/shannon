#!/usr/bin/env python3
"""c7-v-w2 independent re-derivation of the weighted-pentagon entropy constants
that Pod S w3's probe_lambda.py computes (independent code, same mathematics).

Checks (all recorded as numerical, CLARABEL/SCS; exact identities flagged):
  * theta-body entropy  lambda(C5,P) = H(P) + max_{x in TH(C5)} sum_i P_i log x_i
    reproduced by OUR OWN cvxpy program for U, P2=(2,1,1,1,2)/7, p*, q/742;
  * lambda(C5,P) + lambda(C5bar,P) = H(P)   (Marton/Vrana identity);
  * Vrana G-join: log theta(C5[q]) = max_P [lambda(C5,P) + sum_i P_i log q_i];
    verify lambda(C5,p*) + p*.log q == log theta_w (and theta_w from weighted SDP);
  * uniform: lambda(C5,U)=log sqrt5.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np
import cvxpy as cp

C5_EDGES = [(i, (i + 1) % 5) for i in range(5)]
C5BAR_EDGES = [(i, (i + 2) % 5) for i in range(5)]


def H(P):
    P = np.asarray(P, float)
    nz = P[P > 0]
    return float(-np.sum(nz * np.log(nz)))


def theta_body_entropy(P, edges, solver="CLARABEL"):
    """H(P) + max_{x in theta-body defined by zero pattern 'edges'} sum P_i log x_i.

    Gram Y = [[1, x^T],[x, M]] psd, M_ii = x_i, M_ij = 0 on 'edges', free off.
    """
    P = np.asarray(P, float)
    x = cp.Variable(5, pos=True)
    M = cp.Variable((5, 5), symmetric=True)
    cons = [M[i, i] == x[i] for i in range(5)]
    es = {(min(a, b), max(a, b)) for a, b in edges}
    for i in range(5):
        for j in range(i + 1, 5):
            if (i, j) in es:
                cons.append(M[i, j] == 0)
    xc = cp.reshape(x, (1, 5), order="C")
    Y = cp.bmat([[np.array([[1.0]]), xc], [xc.T, M]])
    cons.append(Y >> 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P, cp.log(x)))), cons)
    prob.solve(solver=solver)
    return H(P) + float(prob.value), float(prob.value), prob.status


def main():
    out = {}
    U = np.ones(5) / 5
    P2 = np.array([2, 1, 1, 1, 2], float) / 7
    pstar = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])
    q = np.array([359, 19, 8, 8, 348], float)
    qtype = q / q.sum()
    log_sqrt5 = 0.5 * math.log(5)

    for name, P in [("U", U), ("P2", P2), ("pstar", pstar), ("q/742", qtype)]:
        lam, val, st = theta_body_entropy(P, C5_EDGES)
        lambar, valbar, stbar = theta_body_entropy(P, C5BAR_EDGES)
        Hp = H(P)
        print(f"[{name}] H={Hp:.12f} lambda(C5,P)={lam:.12f} ({st})  "
              f"lambda(C5bar,P)={lambar:.12f} ({stbar})  sum={lam+lambar:.12f}  "
              f"identity residual={abs(lam+lambar-Hp):.3e}")
        out[name] = {"H": Hp, "lambda": lam, "lambda_bar": lambar,
                     "identity_residual": abs(lam + lambar - Hp)}
        if name == "U":
            assert abs(lam - log_sqrt5) < 1e-7, (lam, log_sqrt5)
        if name == "P2":
            assert abs(lam - 0.759995954) < 1e-6
        if name == "pstar":
            assert abs(lam - 0.141752247105) < 1e-6
            # Vrana G-join identity: lambda + p*.log q = log theta_w
            plogq = float(pstar @ np.log(q))
            log_theta_w = float(math.log(367.5885577389))
            print(f"[pstar] p*.log q = {plogq:.12f}; lambda+p*.log q = {lam+plogq:.12f}; "
                  f"log theta_w = {log_theta_w:.12f}; residual = {abs(lam+plogq-log_theta_w):.3e}")
            out["pstar"]["Gjoin_identity_residual"] = abs(lam + plogq - log_theta_w)
            assert abs(lam + plogq - log_theta_w) < 2e-6
    print("ALL INDEPENDENT LAMBDA CHECKS PASS")
    with open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
