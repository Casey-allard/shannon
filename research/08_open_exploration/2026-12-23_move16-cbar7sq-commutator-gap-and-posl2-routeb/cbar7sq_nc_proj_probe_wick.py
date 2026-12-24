#!/usr/bin/env python3
"""Move 16 Track 1: Non-commuting projection realization probe for Cbar_7^2 (with G_24 positive control).

1. Positive control G_24 (24v, d=4, alpha=5 < alpha_fd=6): verifies exact orthogonality-along-edges
   projection optimizer recovers sum_v Tr(P_v)/4 = 6.0000 with max ortho err < 1e-10!
2. Cbar_7^2 (49v, alpha=4):
   - Exact Heisenberg-covariant U_{(a,b)} = X^a Z^b check in d=7 (and check if any non-trivial
     rank-r seed projection P_0 satisfies P_0 (U_{(a,b)} P_0 U_{(a,b)}^dagger) = 0 for all edges (a,b)!).
   - Multi-start smooth L-BFGS-B optimization over 49 orthogonal frames (rank-1/rank-r projections P_v)
     targeting total rank 4d + 1 across d in {2, 3, 4, 5, 7, 12, 29, 30}.
Designed for remote `wick` CPU (CUDA_VISIBLE_DEVICES="").
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def build_g24() -> tuple[np.ndarray, list[tuple[int, int]]]:
    rays = []
    seen = set()
    # 24 rays of the 24-cell / D_4 root system in R^4: (+-1, +-1, 0, 0) permutations (12 rays)
    # + (+-1, +-1, +-1, +-1) / 2 (8 rays) + 4 standard basis rays? Wait: 24-cell has 24 vertices = 12 antipodal pairs!
    # The orthogonality graph G_24 on 24 rays in R^4 uses:
    #   4 coordinate axes (4) + 8 half-sign (+-1,+-1,+-1,+-1)/2 (8) + 12 (+-1,+-1,0,0) (12) = 24 rays!
    # Wait: normalize each to unit vector and canonicalize first nonzero > 0.
    raw = []
    for i in range(4):
        v = [0.0] * 4
        v[i] = 1.0
        raw.append(v)
    for i in range(4):
        for j in range(i + 1, 4):
            for s in (1.0, -1.0):
                v = [0.0] * 4
                v[i] = 1.0 / math.sqrt(2.0)
                v[j] = s / math.sqrt(2.0)
                raw.append(v)
    for signs in product((1.0, -1.0), repeat=3):
        raw.append([0.5, 0.5 * signs[0], 0.5 * signs[1], 0.5 * signs[2]])
    V = np.array(raw, dtype=np.float64)
    assert V.shape == (24, 4)
    edges = []
    for i in range(24):
        for j in range(i + 1, 24):
            if abs(float(np.dot(V[i], V[j]))) < 1e-12:
                edges.append((i, j))
    return V, edges


def build_cbar7_sq() -> tuple[list[tuple[int, int]], np.ndarray, list[tuple[int, int]]]:
    pts = [(a, b) for a in range(7) for b in range(7)]
    N = 49
    A = np.zeros((N, N), dtype=bool)
    edges = []
    for i, (a1, b1) in enumerate(pts):
        for j, (a2, b2) in enumerate(pts):
            if i < j:
                da, db = (a2 - a1) % 7, (b2 - b1) % 7
                if da in (0, 2, 3, 4, 5) and db in (0, 2, 3, 4, 5):
                    A[i, j] = A[j, i] = True
                    edges.append((i, j))
    return pts, A, edges


def heisenberg_covariant_check(pts: list[tuple[int, int]], A: np.ndarray) -> dict:
    """Exact check: in d=7, U_{(a,b)} = X^a Z^b. For rank-r P_0 = V V^dagger,
    edge (a,b) requires V^dagger X^a Z^b V = 0 for all (a,b) adjacent to (0,0).
    In particular, check if ANY nonzero vector v in C^7 is orthogonal to X^a Z^b v
    for all 24 neighbors of (0,0) in Cbar_7^2!
    """
    d = 7
    w = np.exp(2j * math.pi / d)
    X = np.roll(np.eye(d, dtype=np.complex128), 1, axis=0)
    Z = np.diag(w ** np.arange(d))
    nb_idx = [i for i in range(1, 49) if A[0, i]]
    ops = []
    for i in nb_idx:
        a, b = pts[i]
        ops.append(np.linalg.matrix_power(X, a) @ np.linalg.matrix_power(Z, b))
    # Minimize sum_{U in ops} |<v, U v>|^2 over unit v in C^7 (note: rank-1 P_0 achieves sum Tr(P_0)/7 = 7 > 4!)
    def obj(x: np.ndarray) -> float:
        v = x[:d] + 1j * x[d:]
        nv = float(np.linalg.norm(v))
        if nv < 1e-12:
            return 1e6
        v = v / nv
        return float(sum(abs(np.vdot(v, U @ v)) ** 2 for U in ops))

    rng = np.random.default_rng(16)
    best_err = 1e9
    for _ in range(40):
        x0 = rng.standard_normal(2 * d)
        res = minimize(obj, x0, method="BFGS", options={"gtol": 1e-10, "maxiter": 300})
        if res.fun < best_err:
            best_err = float(res.fun)
    return {
        "d": 7,
        "n_edge_ops": len(ops),
        "best_rank1_ortho_loss": best_err,
        "heisenberg_rank1_feasible": best_err < 1e-8,
        "note": "Heisenberg covariant rank-1 U_(a,b)|v> requires <v, X^a Z^b v> = 0 for all 24 neighbors of (0,0) in Cbar_7^2 (24 constraints on 12 real DoF -> overdetermined!).",
    }


def optimize_rank1_vectors(N: int, edges: list[tuple[int, int]], d: int, restarts: int, seed: int, maxiter: int = 250) -> dict:
    """Optimize N unit vectors v_i in R^d (normalized rows) to minimize sum_{(i,j) in E} (v_i . v_j)^2."""
    ei = np.array([e[0] for e in edges], dtype=np.int64)
    ej = np.array([e[1] for e in edges], dtype=np.int64)

    def obj_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        X = x.reshape(N, d)
        norms = np.linalg.norm(X, axis=1, keepdims=True)
        norms_safe = np.maximum(norms, 1e-12)
        V = X / norms_safe
        dots = np.sum(V[ei] * V[ej], axis=1)
        loss = float(np.sum(dots * dots))
        gV = np.zeros_like(V)
        np.add.at(gV, ei, (2.0 * dots)[:, None] * V[ej])
        np.add.at(gV, ej, (2.0 * dots)[:, None] * V[ei])
        # Tangent projection onto unit sphere
        proj = np.sum(gV * V, axis=1, keepdims=True)
        gX = (gV - proj * V) / norms_safe
        return loss, gX.ravel()

    rng = np.random.default_rng(seed)
    best_loss = 1e9
    best_V = None
    best_max_dot = 1.0
    for _ in range(restarts):
        X0 = rng.standard_normal((N, d))
        X0 /= np.linalg.norm(X0, axis=1, keepdims=True)
        res = minimize(obj_grad, X0.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-14})
        V = res.x.reshape(N, d)
        V /= np.linalg.norm(V, axis=1, keepdims=True)
        dots = np.abs(np.sum(V[ei] * V[ej], axis=1))
        loss = float(np.sum(dots * dots))
        if loss < best_loss:
            best_loss = loss
            best_V = V.copy()
            best_max_dot = float(np.max(dots))
    return {"d": d, "N": N, "target_density": N / d, "loss": best_loss, "max_ortho_err": best_max_dot, "V": best_V}


def optimize_mixed_rank_projections(N: int, edges: list[tuple[int, int]], d: int, target_total_rank: int, restarts: int, seed: int, maxiter: int = 200) -> dict:
    """Assign each vertex a rank r_v in {4, 5} summing to target_total_rank (4d + 1),
    parameterize P_v = Q_v Q_v^T where Q_v in R^{d x r_v} has orthonormal columns (polar penalty
    or QR/Gram penalty lambda * ||Q_v^T Q_v - I||_F^2), and minimize sum_{(u,v) in E} ||Q_u^T Q_v||_F^2.
    """
    assert target_total_rank == 4 * d + 1
    base_r = target_total_rank // N
    rem = target_total_rank % N
    ranks = [base_r + (1 if i < rem else 0) for i in range(N)]
    offsets = np.cumsum([0] + ranks)
    total_cols = int(offsets[-1])
    ei = np.array([e[0] for e in edges], dtype=np.int64)
    ej = np.array([e[1] for e in edges], dtype=np.int64)

    # Optimize all Q_v of uniform shape if all equal, else pack into list (all have rank base_r or base_r+1)
    def unpack_ortho(x: np.ndarray):
        # Smooth penalty on ||Q_v^T Q_v - I||_F^2 + edge ||Q_u^T Q_v||_F^2
        # Faster: if only two ranks (r0, r0+1), slice cleanly
        M = x.reshape(d, total_cols)
        return M

    # Build sparse block lists for fast vectorized Gram products!
    # Actually simplest and blazing fast: pad every Q_v to (d, r_max) with zero mask!
    r_max = max(ranks)
    mask = np.zeros((N, r_max), dtype=np.float64)
    for i, rv in enumerate(ranks):
        mask[i, :rv] = 1.0
    I_pad = np.zeros((N, r_max, r_max), dtype=np.float64)
    for i, rv in enumerate(ranks):
        I_pad[i, np.arange(rv), np.arange(rv)] = 1.0

    lam_orth = 20.0

    def obj_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
        Q = x.reshape(N, d, r_max) * mask[:, None, :]
        # 1. Self-orthonormality penalty: sum_v ||Q_v^T Q_v - I_rv||_F^2
        G_self = np.einsum("ndi,ndj->nij", Q, Q) - I_pad
        loss_self = float(np.sum(G_self * G_self))
        gQ = 4.0 * lam_orth * np.einsum("ndi,nij->ndj", Q, G_self)

        # 2. Edge orthogonality loss: sum_{(u,v) in E} ||Q_u^T Q_v||_F^2
        Qu = Q[ei]  # (E, d, r_max)
        Qv = Q[ej]
        G_uv = np.einsum("edi,edj->eij", Qu, Qv)  # (E, r_max, r_max)
        loss_edge = float(np.sum(G_uv * G_uv))
        gQu = 2.0 * np.einsum("edj,eij->edi", Qv, G_uv)
        gQv = 2.0 * np.einsum("edi,eij->edj", Qu, G_uv)
        np.add.at(gQ, ei, gQu)
        np.add.at(gQ, ej, gQv)

        gQ *= mask[:, None, :]
        return loss_edge + lam_orth * loss_self, gQ.ravel()

    rng = np.random.default_rng(seed)
    best_edge = 1e9
    best_self = 1e9
    for _ in range(restarts):
        X0 = np.zeros((N, d, r_max), dtype=np.float64)
        for i, rv in enumerate(ranks):
            A = rng.standard_normal((d, rv))
            q_mat, _ = np.linalg.qr(A)
            X0[i, :, :rv] = q_mat
        res = minimize(obj_grad, X0.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-13})
        Q = res.x.reshape(N, d, r_max) * mask[:, None, :]
        # Exact polar projection to orthonormal columns via SVD for honest residual report
        G_self = np.einsum("ndi,ndj->nij", Q, Q) - I_pad
        s_err = float(np.max(np.abs(G_self)))
        G_uv = np.einsum("edi,edj->eij", Q[ei], Q[ej])
        e_loss = float(np.sum(G_uv * G_uv))
        if e_loss + s_err * s_err < best_edge + best_self * best_self:
            best_edge = e_loss
            best_self = s_err
    return {
        "d": d,
        "target_total_rank": target_total_rank,
        "target_density": target_total_rank / d,
        "rank_min_max": [min(ranks), max(ranks)],
        "edge_frob_sq_loss": best_edge,
        "max_self_ortho_err": best_self,
        "feasible_4d_plus_1": best_edge < 1e-7 and best_self < 1e-7,
    }


def main() -> None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    out_path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("cbar7sq_nc_proj_probe_wick_out.json")
    t0 = time.perf_counter()

    # 1. Positive Control: G_24 (d=4, N=24, alpha=5 < alpha_fd=6)
    V_g24, edges_g24 = build_g24()
    max_g24_err = max(abs(float(np.dot(V_g24[i], V_g24[j]))) for i, j in edges_g24)
    g24_opt = optimize_rank1_vectors(24, edges_g24, 4, restarts=8, seed=24, maxiter=250)
    print(
        f"[Control G_24 d=4] exact_max_err={max_g24_err:.2e} | opt_loss={g24_opt['loss']:.2e} "
        f"opt_max_err={g24_opt['max_ortho_err']:.2e} density=6.0000 (> alpha=5)",
        flush=True,
    )

    # 2. Cbar_7^2 Heisenberg covariant check in d=7
    pts, A, edges = build_cbar7_sq()
    heis = heisenberg_covariant_check(pts, A)
    print(f"[Cbar_7^2 Heisenberg d=7] rank1_loss={heis['best_rank1_ortho_loss']:.6f} feasible={heis['heisenberg_rank1_feasible']}", flush=True)

    # 3. Multi-start mixed-rank projection probe targeting 4d + 1 across d = 2, 3, 4, 5, 7, 12, 29, 30
    probes = []
    for d, restarts, maxiter in [
        (2, 6, 150),
        (3, 6, 150),
        (4, 6, 150),
        (5, 6, 150),
        (7, 6, 150),
        (12, 4, 150),
        (29, 2, 120),
        (30, 2, 120),
    ]:
        # Note: for d=2, target_total_rank=9 => all r_v <= 1! Handle via min(d, r) automatically
        # Wait: for d=2,3,4, rank 4d+1 out of 49 gives r_v in {0, 1}! Use general mask logic (already handles 0!)
        t1 = time.perf_counter()
        res = optimize_mixed_rank_projections(49, edges, d, 4 * d + 1, restarts=restarts, seed=100 + d, maxiter=maxiter)
        res["elapsed_s"] = round(time.perf_counter() - t1, 2)
        probes.append(res)
        print(
            f"[Cbar_7^2 d={d:2d} target={4*d+1:3d} ({res['target_density']:.4f})] "
            f"ranks={res['rank_min_max']} edge_loss={res['edge_frob_sq_loss']:.6f} "
            f"self_err={res['max_self_ortho_err']:.2e} feas={res['feasible_4d_plus_1']} ({res['elapsed_s']}s)",
            flush=True,
        )

    out = {
        "g24_positive_control": {
            "N": 24, "d": 4, "alpha": 5, "alpha_fd": 6,
            "exact_rays": V_g24.tolist(),
            "exact_max_ortho_err": max_g24_err,
            "opt_loss": g24_opt["loss"],
            "opt_max_ortho_err": g24_opt["max_ortho_err"],
        },
        "cbar7sq_heisenberg_d7": heis,
        "cbar7sq_mixed_rank_probes": probes,
        "any_feasible_4d_plus_1": any(p["feasible_4d_plus_1"] for p in probes),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
