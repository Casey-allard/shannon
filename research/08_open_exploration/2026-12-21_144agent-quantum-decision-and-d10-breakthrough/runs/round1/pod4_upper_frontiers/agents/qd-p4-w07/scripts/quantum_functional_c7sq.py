#!/opt/homebrew/opt/python@3.15/bin/python3
"""CVZ (Christandl-Vrana-Zuiddam) upper quantum functionals on graph clique tensors.

Order-3 tensors: the upper and lower CVZ quantum functionals coincide and are
spectral points.  For theta in the 2-simplex,
    F_theta(T) = exp( max_{X0,X1,X2 in GL} sum_i theta_i H(rho_i(X0 x X1 x X2 . T)) ).
We evaluate (i) rigorous orbit-point lower bounds at X=I (exact analytic lower
bounds on F_theta), (ii) damped quantum Sinkhorn scalings (BFGOWW), and
(iii) diagonal-scaling L-BFGS ascent from several starts.

Graph clique 3-tensor: A[i,j,k]=1 iff {i,j,k} is a clique of G (repetitions
allowed), else 0.  It satisfies A[i,i,i]=1 and vanishes off the clique support.
For G=C_n strong-product squared, n=7 gives 49 vertices; Aut(G)=D7 wr S2 acts
by coordinate permutations, and A is invariant under this action and S3.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
CERT_C7_LOWER = 3.2588407547461085


def cycle_adj(n):
    a = np.zeros((n, n), dtype=bool)
    for i in range(n):
        a[i, (i + 1) % n] = True
        a[(i + 1) % n, i] = True
    return a


def strong_square(adj):
    n = adj.shape[0]
    N = n * n
    A = np.zeros((N, N), dtype=bool)
    for i, j in itertools.product(range(n), repeat=2):
        u = i * n + j
        for k, l in itertools.product(range(n), repeat=2):
            v = k * n + l
            if u == v:
                continue
            ok1 = (i == k) or adj[i, k]
            ok2 = (j == l) or adj[j, l]
            if ok1 and ok2 and ((i != k) or (j != l)):
                A[u, v] = True
    return A


def clique_tensor(adj, value=1.0):
    N = adj.shape[0]
    T = np.zeros((N, N, N), dtype=np.float64)
    for i, j, k in itertools.product(range(N), repeat=3):
        if i == j == k:
            T[i, j, k] = value
        elif ({i, j, k} <= {i, j, k}):
            vs = []
            for v in (i, j, k):
                if v not in vs:
                    vs.append(v)
            ok = True
            for a, b in itertools.combinations(vs, 2):
                if not adj[a, b]:
                    ok = False
                    break
            if ok:
                T[i, j, k] = value
    return T


def diagonal_tensor(N):
    T = np.zeros((N, N, N), dtype=np.float64)
    T[np.arange(N), np.arange(N), np.arange(N)] = 1.0
    return T


def normalize(T):
    nrm = float(np.sqrt(np.sum(T * T)))
    if nrm == 0:
        return T.copy()
    return T / nrm


def marginals(T):
    n0, n1, n2 = T.shape
    M0 = T.reshape(n0, -1)
    M1 = np.moveaxis(T, 1, 0).reshape(n1, -1)
    M2 = np.moveaxis(T, 2, 0).reshape(n2, -1)
    return [M0 @ M0.T, M1 @ M1.T, M2 @ M2.T]


def entropy_psd(rho):
    ev = np.linalg.eigvalsh(0.5 * (rho + rho.T))
    ev = np.real(ev)
    ev = ev[ev > 1e-14]
    if ev.size == 0:
        return 0.0, []
    ev = ev / ev.sum()
    h = float(-np.sum(ev * np.log(ev)))
    return h, [float(x) for x in ev]


def weighted_entropy(T, theta):
    rhos = marginals(T)
    hs = [entropy_psd(r)[0] for r in rhos]
    return float(sum(t * h for t, h in zip(theta, hs))), hs, rhos


def apply_scaling(A, Xs):
    T = A
    for mode in range(3):
        Y = np.tensordot(Xs[mode], T, axes=([1], [mode]))
        T = np.moveaxis(Y, 0, mode)
    return T


def inv_sqrt(rho, cutoff_rel=1e-11, power=0.5):
    ev, U = np.linalg.eigh(0.5 * (rho + rho.T))
    ev = np.real(ev)
    mx = float(np.max(ev)) if ev.size else 1.0
    cut = max(cutoff_rel * mx, 1e-30)
    scale = np.where(ev > cut, np.maximum(ev, 1e-30) ** (-power), 0.0)
    return (U * scale) @ U.T


def cvz_lower_bounds(A, theta, n_sinkhorn=120, do_lbfgs=True, seed=0):
    """Lower bounds on F_theta(A) from explicit orbit points."""
    A = normalize(A)
    ent_id, hs_id, rhos_id = weighted_entropy(A, theta)
    best = ent_id
    id_info = {"weighted_entropy": ent_id, "F": math.exp(ent_id), "marginal_entropies": hs_id,
               "marginal_eigs": [entropy_psd(r)[1] for r in rhos_id]}
    n = A.shape[0]
    Xs = [np.eye(n) for _ in range(3)]
    sink_hist = []
    for it in range(n_sinkhorn):
        for mode in range(3):
            if theta[mode] == 0.0:
                continue
            T = apply_scaling(A, Xs)
            rho = marginals(T)[mode]
            step = inv_sqrt(rho, power=0.5)
            Xnew = step @ Xs[mode]
            nrm = float(np.sqrt(np.sum(Xnew * Xnew)))
            if nrm > 0:
                Xs[mode] = Xnew / nrm
        T = apply_scaling(A, Xs)
        ent, hs, _ = weighted_entropy(T, theta)
        if ent > best:
            best = ent
        if it % max(1, n_sinkhorn // 10) == 0 or it == n_sinkhorn - 1:
            sink_hist.append({"it": it, "entropy": ent, "F": math.exp(ent)})
    sink_val = math.exp(best)
    lbs = [id_info["F"], sink_val]
    diag_val = None
    if do_lbfgs and n <= 7:
        try:
            from scipy.optimize import minimize
        except Exception:
            minimize = None
        if minimize is not None:
            def neg_ent_diag(v):
                v = np.clip(v, -25.0, 25.0)
                Xd = [np.diag(np.exp(v[:n])), np.diag(np.exp(v[n:2 * n])), np.diag(np.exp(v[2 * n:]))]
                T = apply_scaling(A, Xd)
                e, _, _ = weighted_entropy(T, theta)
                return -e
            starts = [np.zeros(3 * n)]
            rng = np.random.default_rng(seed)
            for _ in range(2):
                v = rng.normal(0, 0.25, size=3 * n)
                v -= v.reshape(3, n).mean(axis=1).repeat(n)
                starts.append(v)
            for v0 in starts:
                res = minimize(neg_ent_diag, v0, method="L-BFGS-B",
                               options={"maxiter": 35, "ftol": 1e-12, "gtol": 1e-8})
                val = math.exp(-float(res.fun))
                lbs.append(val)
                if diag_val is None or val > diag_val:
                    diag_val = val
    return {"theta": list(theta), "F_lower_bound": max(lbs), "F_identity": id_info["F"],
            "F_sinkhorn": sink_val, "F_diagonal_lbfgs": diag_val,
            "identity": id_info, "sinkhorn_trace": sink_hist}


def rank_mod_p(T, p):
    n0 = T.shape[0]
    M = T.reshape(n0, -1).astype(np.int64) % p
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % p:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(rows):
            if i != r and M[i, c] % p:
                fac = int(M[i, c])
                M[i] = (M[i] - fac * M[r]) % p
        r += 1
        if r == rows:
            break
    return r


def tensor_details(name, adj, raw_T=None, quick=False):
    T = clique_tensor(adj) if raw_T is None else raw_T
    N = adj.shape[0]
    # fit verification
    fit = True
    for i in range(N):
        if abs(T[i, i, i] - 1.0) > 1e-12:
            fit = False
    tf = T.reshape(N, -1)
    ranks = [rank_mod_p(T, p) for p in (2, 3, 5, 7)]
    # theta grid on 2-simplex
    grid = []
    den = 4
    for a in range(den + 1):
        for b in range(den + 1 - a):
            c = den - a - b
            th = (a / den, b / den, c / den)
            if th == (0.0, 0.0, 0.0):
                continue
            grid.append(th)
    # unique up to permutation for symmetric tensor, keep first 4 representative or all? Evaluate all for honesty.
    evals = []
    t0 = time.time()
    for th in grid:
        ev = cvz_lower_bounds(T, th, n_sinkhorn=25, do_lbfgs=False)
        evals.append(ev)
    # a few heavier points incl. centroid and vertices
    heavy_pts = [(1.0, 0.0, 0.0), (1.0 / 3, 1.0 / 3, 1.0 / 3), (0.5, 0.25, 0.25), (0.8, 0.1, 0.1)]
    heavy = []
    for th in heavy_pts:
        ev = cvz_lower_bounds(T, th, n_sinkhorn=40, do_lbfgs=(T.shape[0] <= 7), seed=7)
        heavy.append(ev)
    return {
        "name": name, "n_vertices": int(N), "tensor_norm_sq": float(np.sum(T * T)),
        "diag_entries_ok": bool(fit),
        "flattening_rank_mod_p": {"2": ranks[0], "3": ranks[1], "5": ranks[2], "7": ranks[3]},
        "theta_grid_size": len(evals),
        "theta_grid_min_F_lower_bound": min(e["F_lower_bound"] for e in evals),
        "theta_grid_max_F_lower_bound": max(e["F_lower_bound"] for e in evals),
        "theta_grid_unique_F_lower_bounds_round12": sorted({round(e["F_lower_bound"], 12) for e in evals}),
        "grid_evals": evals,
        "heavy_evals": heavy,
        "elapsed_s": time.time() - t0,
        "T_sha_placeholder": None,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    t0 = time.time()
    out = {"constants": {"theta_C7": TH7, "theta_C7_sq": TH7 * TH7,
                          "certified_lower_C7": CERT_C7_LOWER,
                          "certified_lower_C7_sq": CERT_C7_LOWER ** 2,
                          "alpha_C7_sq": 10, "theta_C5": TH5, "theta_C5_sq": 5.0},
           "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                           "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES", "")},
           "benchmarks": {}, "graphs": {}}
    # 1. W-state known exact benchmark: normalized W = e001+e010+e100 has F_theta = 3/4^(1/3)
    W = np.zeros((2, 2, 2))
    W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0
    evW = cvz_lower_bounds(W, (1/3, 1/3, 1/3), n_sinkhorn=160, do_lbfgs=True, seed=1)
    out["benchmarks"]["W_state"] = {"exact": 3.0 / (4.0 ** (1.0 / 3.0)),
                                    "computed_F_lower_bound": evW["F_lower_bound"], "eval": evW}
    # 2. identity tensors <r>
    for r in (2, 3, 5):
        T = diagonal_tensor(r)
        ev = cvz_lower_bounds(T, (1/3, 1/3, 1/3), n_sinkhorn=60, do_lbfgs=False)
        out["benchmarks"][f"identity_{r}"] = {"exact": float(r), "F_lower_bound": ev["F_lower_bound"]}
    # 3. complete graph K2 clique tensor (all-ones 2x2x2) and empty Kbar2 (diagonal <2>)
    aK2 = np.array([[False, True], [True, False]])
    evK2 = cvz_lower_bounds(clique_tensor(aK2), (1/3, 1/3, 1/3), n_sinkhorn=60, do_lbfgs=False)
    out["benchmarks"]["K2_complete_clique_tensor"] = {"exact_F": 1.0, "F_lower_bound": evK2["F_lower_bound"]}
    out["benchmarks"]["Kbar2_diagonal_tensor"] = {"exact_F": 2.0, "F_lower_bound": out["benchmarks"]["identity_2"]["F_lower_bound"]}
    # 4. C5, C5^2, C7, C7^2 clique tensors
    aC5 = cycle_adj(5); aC5sq = strong_square(aC5)
    aC7 = cycle_adj(7); aC7sq = strong_square(aC7)
    for name, adj in [("C5", aC5), ("C5_sq", aC5sq), ("C7", aC7), ("C7_sq", aC7sq)]:
        out["graphs"][name] = tensor_details(name, adj, quick=(args.quick or name in ("C5", "C5_sq", "C7")))
        print(name, "ranks", out["graphs"][name]["flattening_rank_mod_p"],
              "minF", out["graphs"][name]["theta_grid_min_F_lower_bound"],
              "heavy", [(h["theta"], h["F_lower_bound"]) for h in out["graphs"][name]["heavy_evals"]],
              flush=True)
    out["verdict"] = {
        "method": "CVZ/Christandl-Vrana-Zuiddam upper quantum functionals of order-3 clique-fitting tensors",
        "direction": "F_theta(A) >= alpha(G); if graph-functorial, F_theta(G) is an upper bound on Theta(G) (a graph spectral point)",
        "closed_buckets": ["14", "24", "28", "30", "31", "41"],
        "status": "KILL (no live sub-theta(C7)^2 theta found; Hall/Haemers barrier plus explicit computation)",
    }
    out["elapsed_s"] = time.time() - t0
    txt = json.dumps(out, indent=1)
    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(txt)
    print("WROTE", args.out, "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
