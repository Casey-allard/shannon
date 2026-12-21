#!/usr/bin/env python3
"""Exact rational KKT verification and multistart local search for n=2 StQP.

M=W_s otimes W_s, W_s=I+s A(C7), on simplex of 49 vertices.
For candidate supports from Phase-9/10 n2_minimizers.json solve exactly over Q:
    M_SS p_S = m 1_S,  sum p_S=1,
check p_S>0, check dual slacks (M p)_j >= m for j outside S, and evaluate the
Hessian on the tangent space (local second-order condition).
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def W(s):
    M = np.zeros((7, 7), dtype=float)
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = M[i, (i - 1) % 7] = s
    return M


def M_of(s):
    return np.kron(W(s), W(s))


def frac_gauss(A, b):
    """Exact Gaussian elimination over fractions; A list of rows of Fraction."""
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r; break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][c] - f * M[col][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def exact_kkt(sfrac: Fraction, support):
    m = len(support)
    # M exact: W entries 1 or sfrac; M[(i,j),(k,l)] = W_ik W_jl
    Wf = [[Fraction(0)] * 7 for _ in range(7)]
    for i in range(7):
        Wf[i][i] = Fraction(1)
        Wf[i][(i + 1) % 7] = sfrac
        Wf[i][(i - 1) % 7] = sfrac
    def Wv(i, j):
        return Wf[i][j]
    def Mv(a, b):
        ia, ja = divmod(a, 7); ib, jb = divmod(b, 7)
        return Wv(ia, ib) * Wv(ja, jb)
    # unknowns p_0..p_{m-1}, mu=mval; equations sum_k M_SS[k,i] p_k - mu =0; sum p=1
    n = m + 1
    A = [[Fraction(0)] * n for _ in range(n)]
    b = [Fraction(0)] * n
    for i in range(m):
        for k in range(m):
            A[i][k] = Mv(support[i], support[k])
        A[i][m] = Fraction(-1)
    for k in range(m):
        A[m][k] = Fraction(1)
    b[m] = Fraction(1)
    sol = frac_gauss(A, b)
    if sol is None:
        return {"singular": True}
    p = sol[:m]; mu = sol[m]
    pos = all(x > 0 for x in p)
    # full Mp exact
    Mp = [sum((Mv(i, j) * p[j] for j in range(m)), Fraction(0)) for i in range(m)]
    res = max(abs(Mp[i] - mu) for i in range(m))
    Sset = set(support)
    slacks = []
    for v in range(49):
        if v in Sset:
            continue
        val = sum((Mv(v, support[j]) * p[j] for j in range(m)), Fraction(0))
        slacks.append(val - mu)
    min_slack = min(slacks) if slacks else None
    # numeric Hessian on tangent (sum delta=0) for second order
    Mf = M_of(float(sfrac))
    H = Mf[np.ix_(support, support)].astype(float)
    # orthonormal basis tangent of 1^T delta=0
    ones = np.ones(m) / math.sqrt(m)
    Qmat = np.eye(m) - np.outer(ones, ones)
    ev = np.linalg.eigvalsh(Qmat @ H @ Qmat)
    # drop zero direction
    ev = np.sort(ev)[:-1]
    return {
        "singular": False,
        "p": [str(x) for x in p],
        "m_exact": str(mu),
        "m_float": float(mu),
        "positive": bool(pos),
        "residual_max": str(res),
        "dual_slack_min": None if min_slack is None else str(min_slack),
        "dual_feasible": bool(min_slack is None or min_slack >= 0),
        "tangent_eig_min": float(ev.min()) if len(ev) else None,
        "tangent_eig_max": float(ev.max()) if len(ev) else None,
        "second_order_local_min": bool(ev.min() >= -1e-9),
        "min_p_float": min(float(x) for x in p),
        "max_p_float": max(float(x) for x in p),
    }


def symmetry_orbit(support):
    S = set(support)
    # D7 x D7 semidirect S2 acting on (x,y)
    import itertools
    def dih_apply(x, k, refl):
        # reflection x->-x then rotation +k
        xx = (-x if refl else x) % 7
        return (xx + k) % 7
    orb = set()
    for k1 in range(7):
        for k2 in range(7):
            for r1 in (0, 1):
                for r2 in (0, 1):
                    for sw in (0, 1):
                        T = []
                        for v in S:
                            x, y = divmod(v, 7)
                            xx = dih_apply(x, k1, r1); yy = dih_apply(y, k2, r2)
                            if sw:
                                xx, yy = yy, xx
                            T.append(xx * 7 + yy)
                        orb.add(frozenset(T))
    return len(orb)


def project_simplex(v):
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    rho = np.nonzero(u * np.arange(1, len(v) + 1) > (css - 1))[0][-1]
    theta = (css[rho] - 1) / (rho + 1.0)
    return np.maximum(v - theta, 0.0)


def multistart_pg(s, nstarts=60, iters=400, seed=1):
    rng = np.random.default_rng(seed)
    M = M_of(s)
    best = (1e9, None)
    minima = {}
    for t in range(nstarts):
        if t == 0:
            p = np.ones(49) / 49
        elif t < 10:
            # sparse random supports
            k = int(rng.integers(2, 15))
            S = rng.choice(49, size=k, replace=False)
            p = np.zeros(49); p[S] = rng.dirichlet(np.ones(k))
        else:
            p = rng.dirichlet(np.ones(49))
        # projected gradient with line search on f=p^T M p
        fp = float(p @ M @ p)
        for it in range(iters):
            g = 2 * (M @ p)
            # candidate step
            for step in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01):
                q = project_simplex(p - step * g)
                fq = float(q @ M @ q)
                if fq < fp - 1e-16:
                    p, fp = q, fq
                    break
            else:
                break
        nz = p[p > 1e-10]
        key = tuple(np.where(p > 1e-7)[0].tolist())
        if key not in minima:
            minima[key] = fp
        if fp < best[0]:
            best = (fp, p.copy())
    return best[0], best[1], len(minima)


def main():
    path = CAMPAIGN / "runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"
    data = json.loads(path.read_text())
    targets = [(Fraction(14, 25), 0.56), (Fraction(29, 50), 0.58), (Fraction(3, 5), 0.60)]
    out = {}
    for sf, sfloat in targets:
        row = min(data, key=lambda r: abs(r["s"] - sfloat))
        p = np.array(row["p"], dtype=float)
        # threshold relative
        supp = [int(i) for i in np.where(p > 1e-10)[0]]
        print("s", sfloat, "row s", row["s"], "support", len(supp), "m file", row["m"], flush=True)
        rec = exact_kkt(sf, supp)
        rec["s_float"] = sfloat
        rec["s_fraction"] = str(sf)
        rec["support"] = supp
        rec["support_size"] = len(supp)
        rec["file_m"] = row["m"]
        rec["orbit_size"] = symmetry_orbit(supp)
        # entropy and targets
        rec["H_file"] = float(-np.sum(p[p > 1e-12] * np.log(p[p > 1e-12])))
        rec["L_n"] = float(-math.log(row["m"]))
        rec["c"] = (rec["H_file"] - rec["L_n"]) / 2.0
        print(" exact:", {k: rec[k] for k in ("m_float", "positive", "dual_feasible",
              "min_p_float", "tangent_eig_min", "second_order_local_min", "orbit_size",
              "H_file", "c")}, flush=True)
        # multistart local search
        val, pbest, nmin = multistart_pg(sfloat, nstarts=40, iters=250, seed=int(sfloat * 1000))
        print(" multistart best", val, "candidate", rec["m_float"], "n local supports", nmin, flush=True)
        rec["multistart_best"] = val
        rec["multistart_lower_than_candidate"] = bool(val < rec["m_float"] - 1e-12)
        if pbest is not None and val < rec["m_float"] - 1e-12:
            Sbest = [int(i) for i in np.where(pbest > 1e-8)[0]]
            rec["multistart_support"] = Sbest
            rec["multistart_kkt"] = exact_kkt(sf, Sbest)
        out[str(sfloat)] = rec
    (OUT / "01_exact_kkt_candidates.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "01_exact_kkt_candidates.json")


if __name__ == "__main__":
    main()
