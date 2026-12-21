#!/usr/bin/env python3
"""n=2 u1-face P2: verify nonlinear vertex p2 and optimize ||p||^2 / entropy.

P2 = {p in Delta_49 : Fourier(p)(k)=0 for k in B^2\\{0}}, B={0,+-1,+-2}.
Use nullspace parameterization around uniform; Frank-Wolfe-like ascent for
convex ||p||^2 and SLSQP multistart; random LP vertex sampling.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

OUT = Path(__file__).resolve().parent.parent / "outputs"
CAMPAIGN = Path(__file__).resolve().parents[6]
U1 = 1.0 / (2 * math.cos(math.pi / 7))
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
B = {0, 1, 2, 5, 6}


def build_constraints(n=2):
    N = 7 ** n
    coords = list(np.ndindex((7,) * n))
    rows = []
    # real Fourier constraints for all k in B^n\{0}
    for k in np.ndindex((7,) * n):
        if k == (0,) * n:
            continue
        if not all(k[i] in B for i in range(n)):
            continue
        dot = np.array([sum(k[t] * coords[x][t] for t in range(n)) for x in range(N)])
        th = 2 * math.pi * dot / 7.0
        rows.append(np.cos(th))
        rows.append(np.sin(th))
    A = np.array(rows)
    # compress to independent rows via SVD
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    r = int(np.sum(s > 1e-9))
    A = Vh[:r, :]  # independent rows (coefficient vectors)
    return coords, A


def load_p2():
    path = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json"
    rows = json.loads(Path(path).read_text())
    row = [r for r in rows if abs(r["s"] - U1) < 1e-12][0]
    p = np.array(row["p"], dtype=float)
    return p / p.sum()


def stats(p):
    nz = p[p > 1e-12]
    return {
        "support": int(len(nz)),
        "norm2": float(np.sum(nz * nz)),
        "H": float(-np.sum(nz * np.log(nz))) if len(nz) else 0.0,
        "min_weight": float(nz.min()) if len(nz) else 0.0,
        "max_weight": float(nz.max()) if len(nz) else 0.0,
    }


def main():
    coords, A = build_constraints(2)
    N = 49
    p0 = np.ones(N) / N
    # nullspace basis of A (A @ v =0)
    U, s, Vh = np.linalg.svd(A, full_matrices=True)
    r = int(np.sum(s > 1e-9))
    Nmat = Vh[r:].T  # N x d
    d = Nmat.shape[1]
    print("constraint rank", r, "null dim", d, flush=True)

    p2 = load_p2()
    print("p2 stats", stats(p2), "residual", np.linalg.norm(A @ p2), "sum", p2.sum(), flush=True)
    # verify p2 in affine: p2-p0 in nullspace
    print("p2 null residual", np.linalg.norm(A @ (p2 - p0)), flush=True)

    # Frank-Wolfe ascent for convex ||p||^2 over polytope
    rng = np.random.default_rng(20261225)
    best = {"norm2": 0.0, "p": None, "H": None}
    vertices = {}
    for trial in range(120):
        if trial == 0:
            p = p2.copy()
        else:
            # random feasible point = p0 + N z (may have negatives; find feasible via LP random objective)
            g = rng.normal(size=N)
            res = linprog(c=g, A_eq=A, b_eq=np.zeros(len(A)), A_ub=-np.eye(N), b_ub=np.zeros(N),
                          bounds=[(None, None)] * N, method="highs")
            # easier LP directly on p variables with sum and A constraints
            Aeq = np.vstack([A, np.ones((1, N))])
            beq = np.concatenate([np.zeros(len(A)), [1.0]])
            res = linprog(c=g, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
            if not res.success:
                continue
            p = res.x
        for it in range(8):
            g_obj = p  # gradient of ||p||^2 is 2p
            Aeq = np.vstack([A, np.ones((1, N))]); beq = np.concatenate([np.zeros(len(A)), [1.0]])
            res = linprog(c=-g_obj, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * N, method="highs")
            if not res.success:
                break
            q = res.x
            if q @ q <= p @ p + 1e-13:
                p = q; break
            # line search for max convex along segment? convex max at endpoint q
            p = q
        st = stats(p)
        key = tuple(np.round(p, 7))
        if key not in vertices:
            vertices[key] = st
        if st["norm2"] > best["norm2"]:
            best = {"norm2": st["norm2"], "p": p.copy(), "H": st["H"], "support": st["support"]}
            print("trial", trial, "best", st, flush=True)
    # SLSQP maximize norm2 from p2 and identity? Use direct p vars with nonneg bounds
    Aeq = np.vstack([A, np.ones((1, N))]); beq = np.concatenate([np.zeros(len(A)), [1.0]])
    def objmax(p): return -float(p @ p)
    def gradmax(p): return -2 * p
    for seed in range(6):
        x0 = p2.copy() if seed == 0 else p0 + rng.normal(scale=0.01, size=N)
        # project x0 onto affine and make nonneg via random LP if needed
        res = minimize(lambda p: (objmax(p), gradmax(p)), x0, jac=True, method="SLSQP",
                       bounds=[(0, 1)] * N,
                       constraints=[{"type": "eq", "fun": lambda p: Aeq @ p - beq, "jac": lambda p: Aeq}],
                       options={"maxiter": 300, "ftol": 1e-14})
        if res.success:
            p = np.maximum(res.x, 0); p /= p.sum()
            st = stats(p)
            if st["norm2"] > best["norm2"]:
                best = {"norm2": st["norm2"], "p": p.copy(), "H": st["H"], "support": st["support"]}
                print("SLSQP seed", seed, "best", st, flush=True)

    # enumerate known p2 and random sampled vertices summary
    allv = list(vertices.values())
    out = {
        "constraint_rank": r, "affine_dim": d,
        "p2_stats": stats(p2),
        "p2_residual": float(np.linalg.norm(A @ p2)),
        "n_vertices_sampled": len(vertices),
        "min_H_sampled": min(v["H"] for v in allv) if allv else None,
        "max_norm2_sampled": max(v["norm2"] for v in allv) if allv else None,
        "best_norm2": best["norm2"],
        "best_H_at_best_norm2": best["H"],
        "best_support": best["support"],
        "floor_norm2": float(7 ** (-4 / 3)),
        "floor_H": float(2 * (2 / 3) * math.log(7)),
        "target17H": float(2 * (17 / 16) * math.log(TH)),
        "best_p": None if best["p"] is None else best["p"].tolist(),
    }
    print("SUMMARY", {k: v for k, v in out.items() if k != "best_p"}, flush=True)
    (OUT / "04_n2_face_opt.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "04_n2_face_opt.json")


if __name__ == "__main__":
    main()
