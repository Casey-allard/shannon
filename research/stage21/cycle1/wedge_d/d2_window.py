#!/usr/bin/env python3
"""Wedge D / D2' window analysis: can an l_p Birkhoff-James umbrella bound beat theta(C_7) soundly?

For a representation (c,u) of G in l_p^N (unit vectors, symmetric BJ-orthogonality on non-edges) put
s_G(p) = max min_i [c,u_i].  With exponent r the bound is theta_p^{(r)}(G) = s_G(p)^{-r}.
Soundness needs r >= r*_p := the critical Bessel exponent.  RIGOROUS lower bounds on r*_p:
    for every graph H with known Theta(H):  r*_p >= e_H(p) := ln Theta(H) / (-ln s_H(p))
(tensor powers of the representation, restricted to an independent set of H^{⊠k}, violate Bessel_r otherwise;
 any feasible representation gives a valid bound since s_found <= s_H).
Gain on C_7 needs r < e_C7(p) := ln theta(C_7) / (-ln s_C7(p)).  Window(p) = (max_H e_H(p), e_C7(p)).
Known-Theta graphs used: C_5 (sqrt5), Paley(13) (sqrt13), Petersen (4), C_7 ⊠ C_7^c (7, product rep),
C_7 itself (Theta >= 3.258840066, gives r* >= ln 3.2588/(-ln s_C7)).
Representations: SDP-exact l_2 optimum, randomly rotated, then SLSQP continuation in p (both directions).
Run: PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python d2_window.py
"""
import json, time, sys
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
from scipy.stats import ortho_group
import cvxpy as cp

LOG_TH7 = np.log(7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7)))
PGRID_UP = [2.0, 2.05, 2.1, 2.2, 2.35, 2.5, 2.75, 3.0]
PGRID_DN = [2.0, 1.95, 1.9, 1.8, 1.7, 1.6, 1.5, 1.4, 1.3]


def J(x, p):
    return np.sign(x) * np.abs(x) ** (p - 1)


def unit(x, p):
    return x / np.sum(np.abs(x) ** p) ** (1.0 / p)


def adj_cycle(n):
    A = np.zeros((n, n), bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def paley(q):
    sq = {(x * x) % q for x in range(1, q)}
    return np.array([[(i != j) and ((i - j) % q in sq) for j in range(q)] for i in range(q)])


def petersen():
    import itertools
    V = list(itertools.combinations(range(5), 2))
    return np.array([[len(set(a) & set(b)) == 0 for b in V] for a in V])


GRAPHS = {"C5": (adj_cycle(5), np.log(5) / 2), "C7": (adj_cycle(7), None),
          "C7c": (~adj_cycle(7) & ~np.eye(7, dtype=bool), None),
          "P13": (paley(13), np.log(13) / 2), "Pet": (petersen(), np.log(4))}


def l2_optimum(A):
    """SDP: max s  s.t. Gram M (n+1)x(n+1) PSD, M00=Mii=1, Mij=0 non-adjacent, M0i>=s."""
    n = len(A)
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    s = cp.Variable()
    cons = [M >> 0, M[0, 0] == 1] + [M[i + 1, i + 1] == 1 for i in range(n)]
    cons += [M[i + 1, j + 1] == 0 for i in range(n) for j in range(i + 1, n) if not A[i, j]]
    cons += [M[0, i + 1] >= s for i in range(n)]
    cp.Problem(cp.Maximize(s), cons).solve(solver=cp.CLARABEL)
    w, V = np.linalg.eigh(M.value)
    keep = w > 1e-7
    X = (V[:, keep] * np.sqrt(w[keep])).T  # columns = vectors, dim = rank
    return float(s.value), X[:, 0], X[:, 1:].T  # c, U (rows)


def solve_p(A, p, U0, c0, iters=800):
    n, N = U0.shape
    NE = [(i, j) for i in range(n) for j in range(i + 1, n) if not A[i, j]]

    def unpack(z):
        U = np.array([unit(u, p) for u in z[: n * N].reshape(n, N)])
        return U, unit(z[n * N: n * N + N], p), z[-1]

    def ineq(z):
        U, c, t = unpack(z)
        return np.array([J(u, p) for u in U]) @ c - t

    def eq(z):
        U, c, t = unpack(z)
        B = np.array([J(u, p) for u in U])
        return np.array([U[i] @ B[j] for i, j in NE] + [U[j] @ B[i] for i, j in NE])

    B0 = np.array([J(unit(u, p), p) for u in U0])
    t0 = float(np.min(B0 @ unit(c0, p)))
    z0 = np.concatenate([U0.reshape(-1), c0, [t0 - 0.05]])
    res = minimize(lambda z: -z[-1], z0, method="SLSQP",
                   constraints=[{"type": "ineq", "fun": ineq}, {"type": "eq", "fun": eq}],
                   options={"maxiter": iters, "ftol": 1e-14})
    U, c, _ = unpack(res.x)
    viol = float(np.max(np.abs(eq(res.x)))) if NE else 0.0
    s = float(np.min(np.array([J(u, p) for u in U]) @ c))
    return s, viol, U, c


def path_task(args):
    name, rot_seed, N_extra = args
    A, _ = GRAPHS[name]
    s2, c, U = l2_optimum(A)
    N = U.shape[1] + N_extra
    U = np.hstack([U, np.zeros((len(U), N_extra))])
    c = np.concatenate([c, np.zeros(N_extra)])
    Q = np.eye(N) if rot_seed == 0 else ortho_group.rvs(N, random_state=rot_seed)
    U, c = U @ Q.T, Q @ c
    out = {}
    for grid in (PGRID_UP, PGRID_DN):
        Uc, cc = U.copy(), c.copy()
        for p in grid:
            s, viol, Un, cn = solve_p(A, p, Uc, cc)
            if viol < 1e-9 and s > 0:
                Uc, cc = Un, cn
                if s > out.get(p, (0,))[0]:
                    out[p] = (s, viol, Un.tolist(), cn.tolist())
    return name, rot_seed, N_extra, s2, out


if __name__ == "__main__":
    t0 = time.time()
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    tasks = [(g, r, e) for g in GRAPHS for r in range(R) for e in (0, 2)]
    best = {g: {} for g in GRAPHS}
    with Pool(30) as pool:
        for name, rs, ne, s2, out in pool.imap_unordered(path_task, tasks):
            for p, v in out.items():
                if v[0] > best[name].get(p, (0,))[0]:
                    best[name][p] = v
    ps = sorted({p for g in best for p in best[g]})
    rows = []
    print("%5s | %8s %8s %8s %8s %8s | %8s %8s %8s %8s %8s %8s | %s" % (
        "p", "s_C5", "s_C7", "s_C7c", "s_P13", "s_Pet", "e_C5", "e_P13", "e_Pet", "e_prod", "e_C7rec", "e_C7", "window"))
    for p in ps:
        s = {g: best[g].get(p, (np.nan,))[0] for g in GRAPHS}
        a7, a7c = -np.log(s["C7"]), -np.log(s["C7c"])
        e = {g: GRAPHS[g][1] / -np.log(s[g]) for g in ("C5", "P13", "Pet")}
        e["prod"] = np.log(7) / (a7 + a7c)
        e["C7rec"] = np.log(3.258840066218353) / a7
        lo = max(e.values())
        eC7 = LOG_TH7 / a7
        eC7c = np.log(1 + 1 / np.cos(np.pi / 7)) / a7c
        q = p / (p - 1)
        row = dict(p=p, s=s, e=e, e_C7=eC7, e_C7c=eC7c, r_naive=max(p, q), lower=lo, window=eC7 - lo,
                   theta_p_C7_at_lower=s["C7"] ** (-lo), theta_p_C7c_at_lower=s["C7c"] ** (-lo))
        rows.append(row)
        print("%5.2f | %8.5f %8.5f %8.5f %8.5f %8.5f | %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f | %+.4f %s" % (
            p, s["C5"], s["C7"], s["C7c"], s["P13"], s["Pet"], e["C5"], e["P13"], e["Pet"], e["prod"], e["C7rec"], eC7,
            eC7 - lo, "OPEN" if eC7 > lo else "closed"), flush=True)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(dict(rows=rows, reps={g: {str(p): best[g][p] for p in best[g]} for g in best},
                       elapsed_s=time.time() - t0), fh)
    print("elapsed %.1fs" % (time.time() - t0))
