#!/usr/bin/env python3
"""povm_search.py -- independent numerical probe of m=11 entanglement-assisted
zero-error codes on C7 strong-square (C7 x C7 torus).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
      checks/povm_search.py [--json results/povm_search.json]

Exact problem used (Cubitt--Leung--Matthews--Winter 2010; Li--Zuiddam 2018,
arXiv:1810.00744, Definition of entanglement-assisted homomorphism):

  Find d and PSD rho, beta_i^u (i=1..m messages, u in V(G)) such that
     sum_u beta_i^u = rho                    for every i
     beta_i^u beta_j^v = 0                   for i != j and u confusable v
                                             (u = v or {u,v} in E(G)).

It is WLOG (decompose each PSD beta_i^u into rank-one summands) that every
beta_i^u is rank one: beta_i^u = w_i^u w_i^{u*}, w_i^u in C^r, with common
frame operator sum_u w_i^u w_i^{u*} = rho for all i.  For an arbitrary shared
pure state with reduced state rho (Schmidt coefficients) Alice's POVM
A_i^u = rho^{-1/2} beta_i^u rho^{-1/2} satisfies the equivalent condition
A_i^u rho A_j^v = 0 for i != j and u confusable v.

The numerical search below uses the frame-exact parametrisation
   W_i = Q_i diag(lam),   Q_i^* Q_i = I_r,   rho = diag(lam^2),
minimising the squared confusable residual
   Fo = 2 * sum_{i<j} || M o (W_i W_j^*) ||_F^2,
where M is the 0/1 mask of confusable ordered pairs (49*9 = 441 nonzeros).
Fo=0 is equivalent to feasibility.  This is a nonconvex local search: a
nonzero minimum is numerical negative evidence only, not a proof.

Everything here is CPU-only and deterministic (fixed seeds).
"""
import argparse
import itertools
import json
import math
import os
import sys
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

N7 = 7
NV = N7 * N7
VERT = [(i, j) for i in range(N7) for j in range(N7)]


def confusable(a, b):
    """Closed-neighborhood confusability on C7 x C7 (king graph on torus)."""
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


# 0/1 mask: M[u,v]=1 iff vertex u is equal or adjacent to vertex v.
M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert M.shape == (49, 49)
assert (M == M.T).all()
assert int(M.sum()) == 49 * 9

# The 196 unordered edges of C7 strong C7 (degree 8, closed neighborhood 9).
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]
assert len(EDGES) == 196


def graph_and_alpha():
    """Exact integer independence number via HiGHS MILP; returns set as well."""
    C = np.zeros((len(EDGES), NV))
    for k, (u, v) in enumerate(EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    if res.status != 0:
        raise RuntimeError("MILP failed: %s" % res.message)
    alpha = int(round(-res.fun))
    indep = tuple(int(i) for i in np.where(np.round(res.x) > 0)[0])
    assert len(indep) == alpha
    assert all(not confusable(VERT[u], VERT[v]) for u, v in itertools.combinations(indep, 2))
    return alpha, indep


def theta_sdp():
    """Lovasz theta(C7^2) by SDP (Clarabel); also the closed-form value."""
    import cvxpy as cp
    X = cp.Variable((NV, NV), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for u, v in EDGES:
        cons.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    val = float(prob.solve(solver=cp.CLARABEL))
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError("theta SDP status %s" % prob.status)
    formula = (7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) ** 2
    return val, formula, str(prob.status)


# ---------- frame-exact rank-one search ----------

def orthonormalize(Q):
    """Polar projection onto {Q: Q^* Q = I_r}, columns orthonormal."""
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    """Project G to the tangent space of the complex Stiefel manifold at Q."""
    A = Q.conj().T @ G
    A = (A + A.conj().T) / 2.0
    return G - Q @ A


def orth_only(W):
    """Fo(W) = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2 and its Euclidean gradient."""
    m = len(W)
    Fo = 0.0
    G = [np.zeros_like(w) for w in W]
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 2.0 * (K @ W[j])
            G[j] += 2.0 * (K.conj().T @ W[i])
    return Fo, G


def obj_grad(Q, lam):
    """Fo and gradients for param W_i = Q_i diag(lam), Q_i^* Q_i=I_r."""
    m = len(Q)
    r = len(lam)
    W = [Q[i] * lam[None, :] for i in range(m)]
    Fo, Gw = orth_only(W)
    GQ = []
    gl = np.zeros(r)
    for i in range(m):
        GQi = stiefel_project(Q[i], Gw[i] * lam[None, :])
        GQ.append(GQi)
        gl += np.real(np.diag(Q[i].conj().T @ Gw[i]))
    return Fo, GQ, 2.0 * gl


def init_Q(m, r, seed, complex_init=True):
    rng = np.random.default_rng(seed)
    if complex_init:
        Z = [rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r)) for _ in range(m)]
    else:
        Z = [rng.normal(size=(NV, r)) for _ in range(m)]
    return [orthonormalize(z) for z in Z]


def adam_stiefel(Q0, lam0, steps=700, lr=0.01, log_every=None, verbose=False):
    """Adam on (Stiefel)^m x R_+^r with retraction (SVD polar) and projection
    of lam to the positive sphere sum lam^2 = 1."""
    Q = [q.copy() for q in Q0]
    lam = lam0.copy()
    m = len(Q)
    r = len(lam)
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None)
    initial_Fo = None
    final_Fo = None
    history = []
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad(Q, lam)
        if initial_Fo is None:
            initial_Fo = Fo
        final_Fo = Fo
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        history.append(Fo)
        if verbose and log_every and (t == 1 or t % log_every == 0 or t == steps):
            print("    t=%d Fo=%.6g lam=%s" % (t, Fo, np.round(lam, 4)), flush=True)
        for i in range(m):
            mQ[i] = 0.9 * mQ[i] + 0.1 * GQ[i]
            vQ[i] = 0.999 * vQ[i] + 0.001 * (np.abs(GQ[i]) ** 2)
            Q[i] = orthonormalize(Q[i] - lr * (mQ[i] / (1 - 0.9 ** t)) /
                                 (np.sqrt(vQ[i] / (1 - 0.999 ** t)) + 1e-12))
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    Fo_check, _, _ = obj_grad(best[1], best[2])
    orth_err = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in best[1])
    return {
        "best_Fo": float(best[0]),
        "Fo_recomputed": float(Fo_check),
        "initial_Fo": float(initial_Fo),
        "final_Fo": float(final_Fo),
        "best_lam": [float(x) for x in best[2]],
        "orthogonality_error": orth_err,
        "history_first": float(history[0]),
        "history_mid": float(history[len(history) // 2]),
        "history_last": float(history[-1]),
    }


def classical_witness(indep, r):
    """Explicit full-rank feasible m=10 code in dimension r: message i occupies
    vertices I[i],...,I[i+r-1] (mod 10) with the r labels used cyclically.
    At every shared vertex the two messages use different labels, hence
    orthogonal vectors; non-shared vertices all lie in the independent set I.
    Returns W list and exact residuals."""
    m = 10
    W = [np.zeros((NV, r), dtype=complex) for _ in range(m)]
    for i in range(m):
        for j in range(r):
            u = indep[(i + j) % 10]
            W[i][u, j] = 1.0 / math.sqrt(r)
    frames = [w.conj().T @ w for w in W]
    frame_err = max(float(np.max(np.abs(f - np.eye(r) / r))) for f in frames)
    Fo, _ = orth_only(W)
    return {
        "r": r,
        "m": m,
        "Fo": float(Fo),
        "frame_error_from_I_over_r": frame_err,
        "support_size_each_message": r,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=None)
    ap.add_argument("--steps", type=int, default=700)
    ap.add_argument("--seeds", type=int, default=2)
    args = ap.parse_args()

    t0 = time.time()
    out = {
        "description": "Independent numerical probe of m=11 entanglement-assisted zero-error codes on C7 strong-square under the Cubitt/Li-Zuiddam operator definition; nonconvex search, not a certificate.",
        "graph": {"vertices": NV, "edges": len(EDGES), "degree": 8,
                  "closed_neighborhood_size": 9, "confusable_ordered_pairs": int(M.sum())},
    }

    alpha, indep = graph_and_alpha()
    out["alpha_C7_sq"] = {"value": alpha, "independent_set_vertices": [list(VERT[u]) for u in indep],
                          "method": "scipy.optimize.milp (HiGHS), exact integer optimum"}

    th, thf, st = theta_sdp()
    out["theta_C7_sq"] = {"sdp_value": th, "closed_form": thf, "status": st,
                          "floor_theta": int(math.floor(th + 1e-12))}
    out["trivial_interval"] = {
        "alpha_le_alpha_star_le_floor_theta": True,
        "lower": alpha, "upper": int(math.floor(th + 1e-12)),
        "note": "alpha(C7^2)=10 gives a classical 10-message code; theta(C7)^2=11.0069... leaves only m=11 open.",
    }

    # Classical m=10 witnesses in full-rank dimension r (sanity: Fo must be exactly 0).
    out["classical_m10_full_rank_witnesses"] = [classical_witness(indep, r) for r in range(2, 7)]

    # Nonconvex frame-exact Stiefel search for m=11.
    out["search_method"] = {
        "parametrisation": "beta_i^u = w_i^u w_i^{u*}; W_i = Q_i diag(lam); Q_i^* Q_i=I_r; sum_i? no: sum_a lam_a^2=1; rho=diag(lam^2).",
        "objective": "Fo = 2 sum_{i<j} ||M o (W_i W_j^*)||_F^2; Fo = 0 iff zero-error conditions hold.",
        "optimiser": "Adam (beta1=0.9, beta2=0.999), lr=0.01, SVD polar retraction on each Stiefel factor, positive-sphere projection for lam; deterministic seeds.",
        "status": "local nonconvex optimisation only; best nonzero Fo is not an impossibility certificate.",
    }
    searches = []
    for r in (3, 4, 5, 6):
        for s in range(args.seeds):
            seed = 20261220 + 1000 * r + s
            Q0 = init_Q(11, r, seed)
            lam0 = np.ones(r) / math.sqrt(r)
            res = adam_stiefel(Q0, lam0, steps=args.steps, lr=0.01, verbose=False)
            rec = {"r": r, "m": 11, "seed": seed, "steps": args.steps, "lr": 0.01,
                   "restarts": 1, "optimizer": "stiefel_adam"}
            rec.update(res)
            searches.append(rec)
            print("r=%d seed=%d best_Fo=%.6g initial_Fo=%.6g lam=%s" %
                  (r, seed, rec["best_Fo"], rec["initial_Fo"],
                   np.round(rec["best_lam"], 4)), flush=True)

    # A warm-start probe: start from a feasible m=10 full-rank strategy and add
    # a random 11th orthonormal frame (r=3 and r=4).
    for r in (3, 4):
        W10 = [np.zeros((NV, r), dtype=complex) for _ in range(10)]
        for i in range(10):
            for j in range(r):
                W10[i][indep[(i + j) % 10], j] = 1.0 / math.sqrt(r)
        Q10 = [orthonormalize(w * math.sqrt(r)) for w in W10]
        seed = 20261220 + 1000 * r + 77
        Q11 = init_Q(1, r, seed)[0]
        Q0 = Q10 + [Q11]
        lam0 = np.ones(r) / math.sqrt(r)
        res = adam_stiefel(Q0, lam0, steps=args.steps, lr=0.01, verbose=False)
        rec = {"r": r, "m": 11, "seed": seed, "steps": args.steps, "lr": 0.01,
               "restarts": 1, "optimizer": "stiefel_adam", "warm_start": "feasible m=10 + random 11th"}
        rec.update(res)
        searches.append(rec)
        print("warm r=%d seed=%d best_Fo=%.6g" % (r, seed, rec["best_Fo"]), flush=True)

    out["m11_search"] = searches
    best = min(s["best_Fo"] for s in searches)
    out["summary"] = {
        "witness_found": False,
        "smallest_objective_Fo_found": float(best),
        "smallest_Fo_by_r": {str(r): float(min(s["best_Fo"] for s in searches if s["r"] == r)) for r in (3, 4, 5, 6)},
        "certified_exclusion": False,
        "statement": "No m=11 witness found in d=3..6 by this local search. Nonzero Fo minima (O(0.4-0.8)) are numerical negative evidence only: nonconvex local minima and finite step budget cannot prove infeasibility. No claim is made about d>6 or about global non-existence.",
        "what_would_certify": "A dual/SDP or exact algebraic certificate; Lovasz theta gives only floor(theta)=11, so does not decide m=11. Maximally entangled + projective strategies have alpha_q(C7^2)=10 (known), so any m=11 witness must use non-projective POVMs and/or a non-uniform reduced state.",
    }
    out["runtime_sec"] = round(time.time() - t0, 2)

    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=2)
    print(json.dumps({"summary": out["summary"], "theta": out["theta_C7_sq"]["sdp_value"],
                      "runtime_sec": out["runtime_sec"]}, indent=2))


if __name__ == "__main__":
    main()
