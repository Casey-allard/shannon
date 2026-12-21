#!/usr/bin/env python3
"""Gibbs variational dual with local potentials on the u1 face P_n.

For f in a local potential class, D_f(p)=E_p[f]+log sum_x exp(-f(x)) satisfies
H(p)<=D_f(p).  Thus a value D_f(p)<ln49 would immediately give a
counterexample H(p)<ln49; values >=ln49 do not certify a lower bound.
We perform alternating minimization of D_f(p) over p in P_n (inner LP) and
f in local 1/2-body classes, to search for low-dual/counterexample points and
measure the local-dual gap to H at known face points.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

OUT = Path(__file__).resolve().parent.parent / "outputs"
B = {0, 1, 2, 5, 6}


def build_Pn(n):
    N = 7 ** n
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=int)
    rows = []
    for k in itertools.product(range(7), repeat=n):
        if k == (0,) * n:
            continue
        if not all(k[t] in B for t in range(n)):
            continue
        dot = (coords @ np.array(k)) % 7
        th = 2 * math.pi * dot / 7.0
        rows.append(np.cos(th)); rows.append(np.sin(th))
    A = np.array(rows, dtype=float)
    # Independent rows via SVD
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    r = int(np.sum(s > 1e-9 * s[0]))
    A = Vh[:r, :]
    # include sum equality separately; return A for zero constraints
    return coords, A


def feature_matrix(coords, n, kind):
    """Return F (N x m) such that f = F @ theta for each potential class."""
    N = len(coords)
    feats = []
    if kind in ("ti1", "ti2", "ti12", "ti_full1", "ti_full12"):
        # one-body phi(x_i): translation invariant sum_i phi(x_i), exclude last value per site
        if kind in ("ti1", "ti12", "ti_full1", "ti_full12"):
            for i in range(n):
                for d in range(6):
                    feats.append((coords[:, i] == d).astype(float))
        if kind in ("ti2", "ti12", "ti_full12"):
            # symmetric 2-body psi(x_i-x_j), one shared psi for all pairs
            for i in range(n):
                for j in range(i + 1, n):
                    diff = (coords[:, i] - coords[:, j]) % 7
                    for d in range(6):
                        feats.append((diff == d).astype(float))
            if kind == "ti_full12":
                # extra per-pair psi_{ij} for i<j, differences 1..6 (0 omitted)
                for i in range(n):
                    for j in range(i + 1, n):
                        diff = (coords[:, i] - coords[:, j]) % 7
                        for d in range(1, 7):
                            feats.append((diff == d).astype(float))
    elif kind == "full12":
        # non-translation-invariant 1-body phi_i(x_i) and 2-body psi_ij(x_i,x_j)
        for i in range(n):
            for d in range(7):
                feats.append((coords[:, i] == d).astype(float))
        for i in range(n):
            for j in range(i + 1, n):
                for a in range(7):
                    for bb in range(7):
                        feats.append(((coords[:, i] == a) & (coords[:, j] == bb)).astype(float))
    elif kind == "full1":
        for i in range(n):
            for d in range(7):
                feats.append((coords[:, i] == d).astype(float))
    else:
        raise ValueError(kind)
    F = np.column_stack(feats) if feats else np.zeros((N, 1))
    # remove duplicate/constant directions via QR-based compression
    # (translation-invariant classes have exact linear redundancies)
    Fm = F - F.mean(axis=0, keepdims=True)
    U, s, Vh = np.linalg.svd(Fm, full_matrices=False)
    r = int(np.sum(s > 1e-9))
    # keep coordinates in original basis: use Vh[:r].T as new features
    Fnew = F @ Vh[:r, :].T
    return Fnew


def D_and_H(p, f):
    N = len(p)
    e = np.exp(-(f - f.min()))
    Z = float(e.sum() * math.exp(-f.min()))
    D = float(p @ f + math.log(Z))
    nz = p[p > 1e-14]
    H = float(-np.sum(nz * np.log(nz)))
    return D, H, Z


def solve_lp_p(A, n, f):
    N = 7 ** n
    # constraints: A p=0, sum p=1, p>=0
    Aeq = np.vstack([A, np.ones((1, N))])
    beq = np.zeros(len(A) + 1); beq[-1] = 1.0
    res = linprog(c=f, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
    if not res.success:
        return None
    p = np.maximum(res.x, 0.0)
    return p / p.sum()


def optimize_f_given_p(F, p, theta0=None, maxiter=300):
    # D(theta)=logsumexp(-F theta)+p^T F theta (we minimize)
    N, m = F.shape
    if theta0 is None:
        theta0 = np.zeros(m)
    def obj(theta):
        f = F @ theta
        fmin = f.min()
        ex = np.exp(-(f - fmin))
        Zs = ex.sum()
        logZ = math.log(Zs) - fmin
        q = ex / Zs
        val = float(p @ f + logZ)
        # grad = E_p[F] - E_q[F]
        grad = p @ F - q @ F
        return val, grad
    res = minimize(obj, theta0, jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "ftol": 1e-18, "gtol": 1e-12, "maxcor": 20})
    return res.x, res.fun


def alternating(n, kind, seed=0, n_outer=30):
    coords, A = build_Pn(n)
    F = feature_matrix(coords, n, kind)
    N = 7 ** n
    rng = np.random.default_rng(seed)
    # initial p: uniform if seed==0 else random face point via LP random cost
    if seed == 0:
        p = np.ones(N) / N
    else:
        c = rng.normal(size=N)
        p = solve_lp_p(A, n, c)
    theta = rng.normal(scale=0.1, size=F.shape[1])
    hist = []
    best = None
    for it in range(n_outer):
        f = F @ theta
        # solve inner LP
        pnew = solve_lp_p(A, n, f)
        if pnew is None:
            break
        p = pnew
        D, H, Z = D_and_H(p, f)
        if best is None or D < best["D"]:
            best = {"D": D, "H": H, "it": it, "p": p.copy(), "theta": theta.copy()}
        hist.append({"it": it, "D": D, "H": H, "support": int(np.sum(p > 1e-8))})
        theta, fval = optimize_f_given_p(F, p, theta0=theta, maxiter=200)
    return {"n": n, "kind": kind, "seed": seed, "best": {k: best[k] for k in ("D", "H", "it")} if best else None,
            "final_theta": theta.tolist(), "history": hist,
            "best_p_support": int(np.sum(best["p"] > 1e-8)) if best else None}


def eval_known_points():
    res = {}
    # known p1, p2 from Phase0 files
    path = OUT.parents[5] / "runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"
    n2 = json.loads(path.read_text())
    targets = {0.56: None, 0.58: None, 0.6: None}
    for s in targets:
        row = min(n2, key=lambda r: abs(r["s"] - s))
        p = np.array(row["p"], dtype=float); p /= p.sum()
        targets[s] = p
    # n=2 uniform and p2 at .56; n=3 hyperplane uniform
    out = {}
    for label, n, p in [("n2_uniform", 2, np.ones(49) / 49), ("n2_p2_.56", 2, targets[0.56])]:
        coords, A = build_Pn(n)
        nz = p[p > 1e-12]
        H = float(-np.sum(nz * np.log(nz)))
        out[label] = {"H": H, "N": len(p), "uniform_H": n * math.log(7), "floor": n * (2 / 3) * math.log(7)}
    # n3 hyperplane H: x0+2x1+3x2=0 uniform on 49 points
    p3 = np.zeros(343)
    inds = []
    for idx, (x0, x1, x2) in enumerate(itertools.product(range(7), repeat=3)):
        if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
            inds.append(idx)
    p3[inds] = 1.0 / len(inds)
    H3 = math.log(len(inds))
    out["n3_hyperplane"] = {"H": H3, "support": len(inds), "floor": 3 * (2 / 3) * math.log(7),
                             "ln49": math.log(49), "uniform_H": 3 * math.log(7)}
    return out


def main():
    out = {}
    targets = {2: 2 * (2 / 3) * math.log(7), 3: 3 * (2 / 3) * math.log(7)}
    out["targets"] = {str(k): v for k, v in targets.items()}
    out["known_points"] = eval_known_points()
    print("known points", out["known_points"], flush=True)
    kinds = ["ti1", "ti2", "ti12", "full12"]
    for n in (2, 3):
        out[str(n)] = {}
        for kind in kinds:
            recs = []
            for seed in (0, 1):
                r = alternating(n, kind, seed=seed, n_outer=20 if n == 3 else 25)
                recs.append(r)
                print("n", n, kind, "seed", seed, "best", r["best"], "support", r["best_p_support"], flush=True)
            out[str(n)][kind] = recs
    # evaluate local dual at known n2 p2 (min over f for fixed p)
    coords, A = build_Pn(2)
    pth = OUT.parents[5] / "runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"
    row = min(json.loads(pth.read_text()), key=lambda r: abs(r["s"] - 0.56))
    p = np.array(row["p"], dtype=float); p /= p.sum()
    evalp = {}
    for kind in kinds + ["full1"]:
        F = feature_matrix(coords, 2, kind)
        th, D = optimize_f_given_p(F, p)
        evalp[kind] = {"D_at_p2_.56": D, "H_at_p2": float(-np.sum(p[p > 1e-12] * np.log(p[p > 1e-12]))), "floor_n2": targets[2]}
        print("at p2 .56", kind, evalp[kind], flush=True)
    out["n2_p2_local_dual"] = evalp
    (OUT / "01_gibbs_local_dual.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "01_gibbs_local_dual.json")


if __name__ == "__main__":
    main()
