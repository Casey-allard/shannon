#!/usr/bin/env python3
"""Wedge D self-audit for D2' (independent re-check of stored witnesses; no optimisation in the checks).

For every stored circulant representation (graph on Z_n, v in R^{n x b}, block handle cb):
  * rebuild u_i = (cyclic shift by i of v) flattened, c = cb on every block, in l_p^{n b};
  * check ||u_i||_p = ||c||_p = 1, and [u_i,u_j] = [u_j,u_i] = 0 for EVERY non-adjacent pair (graph rebuilt here);
  * s = min_i [c,u_i]  and  e_H = ln Theta(H) / (-ln s)   (rigorous lower bound on r*_p if residuals ~ 0).
Gain threshold for C_7: e_C7 = ln theta(C_7) / (-ln s_C7) from the best stored C_7 representation.
A p is CLOSED (no sound l_p umbrella beats theta(C_7) with the representations found) iff max_H e_H > e_C7.
Additionally replays the generic Bessel systems of d2_rstar_search (orthogonality + Bessel sum at r = e_C7 > 1).
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_verify.py
"""
import json, os
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
TH7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))


def J(x, p):
    return np.sign(x) * np.abs(x) ** (p - 1)


def graph(name):
    if name.startswith("E"):
        n = int(name[1:]); adj = set(); th = np.log(n)
    elif name.startswith("P"):
        n = int(name[1:]); adj = {(x * x) % n for x in range(1, n)}; th = np.log(n) / 2
    elif name == "C7c":
        n = 7; adj = {2, 3, 4, 5}; th = None
    elif name.startswith("C"):
        n = int(name[1:]); adj = {1, n - 1}; th = np.log(n // 2) if n % 2 == 0 else (np.log(5) / 2 if n == 5 else None)
    return n, adj, th


def check_rep(name, p, rep):
    n, adj, th = graph(name)
    v = np.array(rep["v"]); cb = np.array(rep["cb"])
    if v.ndim == 1:
        v = v[:, None]
    U = np.array([np.roll(v, i, axis=0).reshape(-1) for i in range(n)])
    c = np.tile(cb, n).reshape(-1) if v.shape[1] == len(cb) else None
    c = (np.ones((n, 1)) * cb[None, :]).reshape(-1)
    nu = np.max(np.abs(np.sum(np.abs(U) ** p, axis=1) - 1))
    nc = abs(np.sum(np.abs(c) ** p) - 1)
    B = J(U, p)
    G = U @ B.T
    res = 0.0
    for i in range(n):
        for j in range(n):
            if i != j and ((i - j) % n) not in adj:
                res = max(res, abs(G[i, j]))
    s = float(np.min(B @ c))
    return dict(norm_err=float(max(nu, nc)), orth_resid=float(res), s=s,
                e=(th / -np.log(s)) if (th is not None and s > 0) else None)


def bessel_sum_max(U, p, r, restarts=40, seed=0):
    rng = np.random.default_rng(seed)
    B = J(U, p)
    f = lambda z: -np.sum(np.abs(B @ (z / np.sum(np.abs(z) ** p) ** (1 / p))) ** r)
    best = 0
    for z0 in list(U) + [rng.standard_normal(U.shape[1]) for _ in range(restarts)]:
        best = max(best, -minimize(f, z0, method="BFGS").fun)
    return best


if __name__ == "__main__":
    circ = json.load(open(os.path.join(HERE, "d2_circulant_out.json")))
    fin = json.load(open(os.path.join(HERE, "d2_calibrators_final_out.json")))
    rs = []
    for tag in ("_out_A", "_out_B"):
        fp = os.path.join(HERE, "d2_rstar_search%s.json" % tag)
        if os.path.exists(fp):
            rs += json.load(open(fp))["summary"]
    rs = {round(r["p"], 4): r for r in rs}
    out, allpass = [], True
    for row in fin["rows"]:
        p = row["p"]
        key7 = "C7@%g" % p
        r7 = check_rep("C7", p, circ["reps"][key7])
        eC7 = np.log(TH7) / -np.log(r7["s"])
        cal = {}
        for nm, rep in row["reps"].items():
            ck = check_rep(nm, p, rep)
            ok = ck["orth_resid"] < 1e-9 and ck["norm_err"] < 1e-9
            allpass &= ok
            cal[nm] = dict(e=ck["e"], orth_resid=ck["orth_resid"], ok=bool(ok))
        best_nm = max(cal, key=lambda k: cal[k]["e"])
        gen = rs.get(round(p, 4))
        gen_info = None
        if gen is not None:
            U = np.array(gen["U"])
            Gm = U @ J(U, p).T
            resid = float(np.max(np.abs(Gm - np.diag(np.diag(Gm)))))
            bs = bessel_sum_max(U, p, eC7)
            gen_info = dict(rstar_lower=gen["rstar_lower"], orth_resid=resid, bessel_sum_at_eC7=float(bs))
        lower = max(cal[best_nm]["e"], gen_info["rstar_lower"] if gen_info else -1)
        verdict = "CLOSED" if lower > eC7 else "OPEN"
        out.append(dict(p=p, s_C7=r7["s"], C7_resid=r7["orth_resid"], e_C7=eC7, calibrators=cal,
                        best_calibrator=best_nm, generic=gen_info, rstar_lower=lower, margin=lower - eC7,
                        verdict=verdict))
        print("p=%.2f  e_C7=%.4f (s=%.5f, resid %.0e)  best calibrator %s e=%.4f  generic r*>=%s  -> r*_p >= %.4f  margin %+.4f  %s" % (
            p, eC7, r7["s"], r7["orth_resid"], best_nm, cal[best_nm]["e"],
            "%.4f" % gen_info["rstar_lower"] if gen_info else "n/a", lower, lower - eC7, verdict))
    json.dump(dict(rows=out, all_witnesses_feasible=bool(allpass)), open(os.path.join(HERE, "d2_verify_out.json"), "w"), indent=1)
    print("all calibrator witnesses feasible:", allpass,
          "| closed at", sum(r["verdict"] == "CLOSED" for r in out), "of", len(out), "p values")
