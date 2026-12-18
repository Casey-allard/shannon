#!/usr/bin/env python3
"""Track M — INDEPENDENT checker for theta certificates (shares no code with m_theta_admm.py).

Input: <cert.npz> written by the solver.  The checker rebuilds the C_7^5 graph from the stored vertex rows with
its own neighbour enumeration (hash lookup of the 242 offsets), recomputes connected components with its own BFS,
and for every component checks:
  UB_c: scalar t = lambda_max(J + Z) (Z_ij = Z_ji = z_e / sqrt2 on edges), computed with scipy.linalg.eigvalsh
        (driver 'evr', different from numpy's), then confirmed by a Cholesky factorisation of (t + delta) I - J - Z.
  LB_c: Xm = stored X with edge entries forced to 0; s = -lambda_min(Xm) + 100 n eps ||Xm||_2, increased until a
        Cholesky factorisation of Xm + s I succeeds; LB_c = (sum Xm + n s)/(tr Xm + n s).
theta(G) is the sum over components (isolated vertices contribute exactly 1).
"""
import itertools
import json
import sys

import numpy as np
import scipy.linalg as sla


def neighbours(rows):
    pos = {tuple(r): i for i, r in enumerate(rows)}
    offs = [o for o in itertools.product((-1, 0, 1), repeat=5) if any(o)]
    nb = [[] for _ in rows]
    for i, r in enumerate(rows):
        for o in offs:
            q = tuple((r[k] + o[k]) % 7 for k in range(5))
            j = pos.get(q)
            if j is not None:
                nb[i].append(j)
    return nb


def components(nb):
    seen = [-1] * len(nb)
    comps = []
    for s in range(len(nb)):
        if seen[s] >= 0:
            continue
        stack, comp = [s], []
        seen[s] = len(comps)
        while stack:
            v = stack.pop()
            comp.append(v)
            for u in nb[v]:
                if seen[u] < 0:
                    seen[u] = len(comps)
                    stack.append(u)
        comps.append(sorted(comp))
    return comps


def main(path):
    d = np.load(path)
    rows = [tuple(int(v) % 7 for v in r) for r in d["P"].tolist()]
    assert len(set(rows)) == len(rows)
    nb = neighbours(rows)
    comps = components(nb)
    ncert = int(d["ncomp"])
    cert = {}
    for k in range(ncert):
        cert[tuple(int(v) for v in d[f"idx_{k}"])] = k
    LB = UB = 0.0
    nontriv = 0
    for comp in comps:
        if len(comp) == 1:
            LB += 1.0
            UB += 1.0
            continue
        nontriv += 1
        k = cert[tuple(comp)]
        n = len(comp)
        loc = {v: i for i, v in enumerate(comp)}
        E = set()
        for v in comp:
            for u in nb[v]:
                if v < u:
                    E.add((loc[v], loc[u]))
        Es = d[f"edges_{k}"]
        assert set(map(tuple, Es.tolist())) == E, "edge list mismatch"
        z = d[f"z_{k}"].astype(np.float64)
        M = np.ones((n, n))
        M[Es[:, 0], Es[:, 1]] += z / np.sqrt(2.0)
        M[Es[:, 1], Es[:, 0]] += z / np.sqrt(2.0)
        lam = float(sla.eigvalsh(M, driver="evr", subset_by_index=[n - 1, n - 1])[0])
        t = lam + 1e-8 * n
        sla.cholesky(t * np.eye(n) - M, lower=True)  # raises if not PD
        UB += t
        X = d[f"X_{k}"].astype(np.float64)
        X = 0.5 * (X + X.T)
        X[Es[:, 0], Es[:, 1]] = 0.0
        X[Es[:, 1], Es[:, 0]] = 0.0
        ev = sla.eigvalsh(X, driver="evr")
        lmin, xnorm = float(ev[0]), float(np.abs(ev).max())
        marg = 100.0 * n * 2.23e-16 * xnorm  # >> LAPACK backward error n*eps*||X||_2
        s = max(0.0, -lmin) + marg
        while True:  # Cholesky success certifies X + sI > 0 (up to its own tiny backward error)
            try:
                sla.cholesky(X + s * np.eye(n), lower=True)
                break
            except sla.LinAlgError:
                s += 10.0 * marg
                marg *= 10.0
        LB += (float(X.sum()) + n * s) / (float(np.trace(X)) + n * s)
    res = {"cert": path, "n": len(rows), "components": len(comps), "nontrivial": nontriv,
           "theta_LB_checked": LB, "theta_UB_checked": UB}
    print(json.dumps(res))
    return res


if __name__ == "__main__":
    out = [main(p) for p in sys.argv[1:]]
