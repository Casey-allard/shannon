#!/usr/bin/env python3
"""Calibration of the PSD sign-rank / box-secant parameter Phi_Box = 1 + r_+.

Run (from anywhere):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      <this script>

Writes JSON evidence to ../outputs/01_box_calibration.json
(relative to the script directory).

Contents
--------
* exact graph constructors (C5, C7, strong products, Haemers G27)
* exact / certified MILP values of alpha for C5, C7, C5^2, C7^2, G27
* explicit rank-2 Gram witnesses for C5 and C7 (r_+ = 2 exactly)
* exact obstruction to r_+(C5) = 1 (rank-1 sign assignment on the non-edge 5-cycle)
* Lovasz theta cross-checks by CLARABEL
* a numerical r_+ search (unit-vector L-BFGS on smooth max non-edge dot) for
  C5^2, C7^2 and G27, with best margins at several ranks.
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, milp, minimize
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


# ----------------------------------------------------------------------------
# graph constructors
# ----------------------------------------------------------------------------
def cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8) + A
    IB = np.eye(B.shape[0], dtype=np.int8) + B
    P = np.kron(IA, IB).astype(np.int8)
    np.fill_diagonal(P, 0)
    return P


def build_g27():
    """Exact Haemers G27 = complement of Schlafli = SRG(27,10,1,5) from 27 lines."""
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    # self-verify SRG(27,10,1,5)
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    non_adj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return verts, A


# ----------------------------------------------------------------------------
# exact alpha by MILP (HiGHS via scipy.optimize.milp)
# ----------------------------------------------------------------------------
def alpha_milp(A: np.ndarray) -> dict:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    rows, cols, vals = [], [], []
    for r, (i, j) in enumerate(edges):
        rows += [r, r]
        cols += [i, j]
        vals += [1.0, 1.0]
    M = csr_matrix((vals, (rows, cols)), shape=(len(edges), n))
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=(0, 1),
        constraints=LinearConstraint(M, -np.inf * np.ones(len(edges)), np.ones(len(edges))),
        options={"mip_rel_gap": 0.0, "presolve": True},
    )
    if not res.success:
        raise RuntimeError(f"MILP failed: {res.message}")
    x = np.rint(res.x).astype(int)
    assert np.all((x == 0) | (x == 1))
    assert all(not (x[i] and x[j]) for i, j in edges)
    val = int(x.sum())
    assert abs(-res.fun - val) < 1e-6
    return {"alpha": val, "witness": [int(i) for i in np.where(x == 1)[0]], "status": res.message}


# ----------------------------------------------------------------------------
# Lovasz theta SDP via CVXPY/CLARABEL
# ----------------------------------------------------------------------------
def theta_sdp(A: np.ndarray) -> float:
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11,
               tol_feas=1e-11, max_iter=500)
    return float(prob.value)


# ----------------------------------------------------------------------------
# r_+ numerical search on unit vectors
# ----------------------------------------------------------------------------
def nonedges_of(A: np.ndarray):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if not A[i, j]]


def eval_vectors(V: np.ndarray, nonedges) -> dict:
    """V: (n, r) rows; returns diag/margin/rank diagnostics."""
    X = V @ V.T
    diag = np.diag(X)
    iu, ju = np.array([e[0] for e in nonedges]), np.array([e[1] for e in nonedges])
    vals = X[iu, ju]
    return {
        "min_nonedge_dot": float(vals.min()),
        "max_nonedge_dot": float(vals.max()),
        "max_diag_dev": float(np.max(np.abs(diag - 1.0))),
        "rank": int(np.linalg.matrix_rank(X, tol=1e-9 * max(1.0, np.max(np.abs(np.linalg.eigvalsh(X)))))),
    }


def optimize_signrank(A: np.ndarray, r: int, seed: int = 0, maxiter: int = 2500,
                      restarts: int = 1, init: np.ndarray | None = None,
                      betas=(30.0, 100.0, 300.0)) -> dict:
    """Minimize smooth max over non-edges of <v_u,v_v> with unit-norm rows.

    Parameterisation V in R^{n x r}, rows normalized after each evaluation.
    Uses L-BFGS-B in float64.  Returns best smooth max and the exact raw max.
    """
    n = A.shape[0]
    ne = nonedges_of(A)
    iu = np.array([e[0] for e in ne])
    ju = np.array([e[1] for e in ne])
    rng = np.random.default_rng(seed)

    def unpack(theta):
        V = theta.reshape(n, r)
        nrm = np.linalg.norm(V, axis=1, keepdims=True)
        return V / np.maximum(nrm, 1e-300), nrm

    def obj(theta, beta):
        V, nrm = unpack(theta)
        dots = np.einsum("ij,ij->i", V[iu], V[ju])
        m = dots.max()
        w = np.exp(beta * (dots - m))
        sm = w.sum()
        f = m + math.log(sm) / beta
        # gradient wrt dots: softmax
        gd = w / sm
        G = np.zeros_like(V)
        np.add.at(G, iu, gd[:, None] * V[ju])
        np.add.at(G, ju, gd[:, None] * V[iu])
        # chain rule through row normalisation V = theta / ||theta||
        proj = G - np.einsum("ij,ij->i", G, V)[:, None] * V
        grad_theta = proj / np.maximum(nrm, 1e-300)
        return float(f), grad_theta.ravel()

    best = None
    for rs in range(restarts):
        if init is not None and rs == 0:
            V0 = init.copy()
        else:
            V0 = rng.standard_normal((n, r))
            V0 /= np.maximum(np.linalg.norm(V0, axis=1, keepdims=True), 1e-300)
        theta = V0.copy().ravel()
        for beta in betas:
            res = minimize(obj, theta, args=(beta,), jac=True, method="L-BFGS-B",
                           options={"maxiter": maxiter, "ftol": 1e-14, "gtol": 1e-10,
                                    "maxcor": 25})
            theta = res.x
            # renormalise rows
            V, _ = unpack(theta)
            theta = V.ravel()
        V, _ = unpack(theta)
        diag = eval_vectors(V, ne)
        sm = float(obj(theta, 300.0)[0])
        cand = {"smooth_max_beta300": sm, **diag}
        if best is None or cand["max_nonedge_dot"] < best["max_nonedge_dot"]:
            best = cand
            best["_V"] = V.copy()
    V = best.pop("_V")
    best["r"] = r
    best["n"] = n
    best["strict_negative"] = bool(best["max_nonedge_dot"] < 0)
    best["V"] = V
    return best


def main():
    t0 = time.time()
    A5, A7 = cycle(5), cycle(7)
    A52 = strong_product(A5, A5)
    A72 = strong_product(A7, A7)
    _, G27 = build_g27()

    out = {"definition": {
        "r_+(G)": "min{rank X : X PSD, X_ii = 1, X_uv < 0 for all non-edges uv (u!=v)}",
        "Phi_Box(G)": "1 + r_+(G)",
    }, "graphs": {
        "C5": {"n": 5, "m": int(A5.sum() // 2)},
        "C7": {"n": 7, "m": int(A7.sum() // 2)},
        "C5^2": {"n": 25, "m": int(A52.sum() // 2)},
        "C7^2": {"n": 49, "m": int(A72.sum() // 2)},
        "G27": {"n": 27, "m": int(G27.sum() // 2), "srg": "(27,10,1,5)"},
    }}

    # ---- exact alpha by MILP --------------------------------------------
    out["alpha"] = {}
    for name, A in [("C5", A5), ("C7", A7), ("C5^2", A52), ("C7^2", A72), ("G27", G27)]:
        res = alpha_milp(A)
        out["alpha"][name] = res
        print(f"alpha({name}) = {res['alpha']} (MILP, {res['status']})")

    # ---- Lovasz theta cross-checks --------------------------------------
    out["vartheta_sdp"] = {}
    for name, A in [("C5", A5), ("C7", A7), ("G27", G27)]:
        th = theta_sdp(A)
        out["vartheta_sdp"][name] = th
        print(f"vartheta_SDP({name}) = {th:.12f}")

    # ---- explicit rank-2 Gram witnesses for C5 and C7 -------------------
    out["explicit_rank2"] = {}
    for name, A, q in [("C5", A5, 5), ("C7", A7, 7)]:
        ang = 2 * np.pi * np.arange(q) / q
        V = np.stack([np.cos(ang), np.sin(ang)], axis=1)
        diag = eval_vectors(V, nonedges_of(A))
        X = V @ V.T
        edges = [(i, j) for i in range(q) for j in range(i + 1, q) if A[i, j]]
        out["explicit_rank2"][name] = {
            **diag,
            "X_edges_min": float(min(X[i, j] for i, j in edges)),
            "X_edges_max": float(max(X[i, j] for i, j in edges)),
            "exact_formula": "v_k=(cos(2*pi*k/q), sin(2*pi*k/q))",
        }
        print(f"explicit rank-2 {name}: max nonedge dot={diag['max_nonedge_dot']:.12f}, "
              f"rank={diag['rank']}")

    # ---- r_+(C5) != 1 : exhaustive sign assignment on non-edge 5-cycle ---
    ne5 = nonedges_of(A5)
    found = []
    for mask in range(1 << 5):
        s = np.array([1 if (mask >> i) & 1 else -1 for i in range(5)])
        if all(s[i] * s[j] == -1 for i, j in ne5):
            found.append(s.tolist())
    out["C5_rank1_obstruction"] = {
        "nonedges": ne5,
        "valid_sign_assignments": found,
        "conclusion": "none: non-edge graph of C5 is an odd 5-cycle, not bipartite",
    }
    print(f"r_+(C5)=1 sign assignments found: {len(found)}")

    # ---- r_+ lower bounds from alpha ------------------------------------
    out["rank_lower_bounds"] = {
        name: an["alpha"] - 1 for name, an in out["alpha"].items()
    }
    print("alpha-1 lower bounds on r_+:", out["rank_lower_bounds"])

    # ---- r_+ numerical search -------------------------------------------
    out["numeric_signrank"] = {}
    # C5^2: alpha=5 => r>=4.  r=4,5,6 probes.
    for r, nrest in [(4, 12), (5, 12), (6, 16)]:
        base = None
        if r >= 6:
            # structured simplex-ish start: random is fine
            base = None
        best = None
        for rs in range(nrest):
            res = optimize_signrank(A52, r, seed=1000 * r + rs, maxiter=1200, restarts=1)
            if best is None or res["max_nonedge_dot"] < best["max_nonedge_dot"]:
                best = res
        best.pop("V", None)
        out["numeric_signrank"][f"C5^2_r{r}"] = best
        print(f"C5^2 r={r}: best max nonedge dot={best['max_nonedge_dot']:.8f} "
              f"(strict={best['strict_negative']})")

    # C7^2: alpha=10 => r>=9.  r=9,10 probes (r=10 known witness in prior work).
    for r, nrest in [(9, 20), (10, 12)]:
        best = None
        for rs in range(nrest):
            res = optimize_signrank(A72, r, seed=2000 * r + rs, maxiter=1000, restarts=1)
            if best is None or res["max_nonedge_dot"] < best["max_nonedge_dot"]:
                best = res
        best.pop("V", None)
        out["numeric_signrank"][f"C7^2_r{r}"] = best
        print(f"C7^2 r={r}: best max nonedge dot={best['max_nonedge_dot']:.8f} "
              f"(strict={best['strict_negative']})")

    # G27: alpha from MILP. Try a ladder of ranks around alpha and theta.
    aG = out["alpha"]["G27"]["alpha"]
    ranks = sorted(set([max(1, aG - 1), aG, aG + 1, aG + 2, aG + 3, 8, 9]))
    for r in ranks:
        best = None
        for rs in range(10):
            res = optimize_signrank(G27, r, seed=3000 * r + rs, maxiter=1200, restarts=1)
            if best is None or res["max_nonedge_dot"] < best["max_nonedge_dot"]:
                best = res
        best.pop("V", None)
        out["numeric_signrank"][f"G27_r{r}"] = best
        print(f"G27 r={r}: best max nonedge dot={best['max_nonedge_dot']:.8f} "
              f"(strict={best['strict_negative']})")

    out["runtime_sec"] = time.time() - t0
    with open(OUT / "01_box_calibration.json", "w") as f:
        json.dump(out, f, indent=2, default=str)
    print("wrote", OUT / "01_box_calibration.json", f"in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
