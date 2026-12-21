#!/usr/bin/env python3
"""Enumerate vertices of C(G) for all unlabeled graphs n<=5 using HSI; compute phi via LP."""
from __future__ import annotations
import itertools, time, json, sys
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection
import importlib.util
spec = importlib.util.spec_from_file_location("sv", "scratch_vertices.py")
sv = importlib.util.module_from_spec(spec); spec.loader.exec_module(sv)


def hsi_vertices(rows, rhs):
    rows = np.asarray(rows, float)
    rhs = np.asarray(rhs, float)
    r, n = rows.shape
    norms = np.linalg.norm(rows, axis=1)
    c = np.zeros(n + 1); c[-1] = -1
    A = np.hstack([rows, norms[:, None]])
    res = linprog(c, A_ub=A, b_ub=rhs, bounds=[(None, None)] * n + [(0, None)], method="highs")
    if not res.success:
        raise RuntimeError("cheb " + res.message)
    x0 = res.x[:n]
    hs = np.hstack([rows, -rhs[:, None]])
    hi = HalfspaceIntersection(hs, x0)
    V = hi.intersections
    V[np.abs(V) < 1e-9] = 0.0
    # dedupe
    out = []
    for v in V:
        if not any(np.allclose(v, u, atol=1e-7) for u in out):
            out.append(v)
    return out


def phi_lp(rows, rhs, n):
    rows = np.asarray(rows, float); rhs = np.asarray(rhs, float)
    # variables b(n), t ; maximize t s.t. rows b <= rhs ; -b_v + t <= 0 ; t>=0
    c = np.zeros(n + 1); c[-1] = -1
    A = np.vstack([
        np.hstack([rows, np.zeros((rows.shape[0], 1))]),
        np.hstack([-np.eye(n), np.ones((n, 1))]),
    ])
    b = np.concatenate([rhs, np.zeros(n)])
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(0, None)] * n + [(0, None)], method="highs")
    if not res.success:
        raise RuntimeError("phi " + res.message)
    return 1.0 / res.x[-1] if res.x[-1] > 0 else float("inf")


def main():
    maxn = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    t0 = time.time()
    graphs = sv.all_unlabeled(maxn)
    print("graphs", len(graphs), "t=%.2f" % (time.time() - t0), flush=True)
    data = []
    for idx, (n, A) in enumerate(graphs):
        rows, rhs, w, cliques, qv, mis = sv.corner_hrep(A)
        if n == 1:
            V = np.array([[0.0], [1.0]])
        else:
            V = hsi_vertices(rows, rhs)
        phi = phi_lp(rows, rhs, n)
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        data.append({"idx": idx, "n": n, "A": A, "w": w, "verts": V, "phi": phi,
                     "alpha": sv.alpha_milp(A), "ncons": len(rhs), "nqv": len(qv), "nmis": len(mis)})
        print("idx %2d n%d edges%s |V|=%-3d phi=%.6f alpha=%d cons=%d qv=%d mis=%d" %
              (idx, n, edges, len(V), phi, data[-1]["alpha"], len(rhs), len(qv), len(mis)), flush=True)
    print("enum time %.2f total verts %d" % (time.time() - t0, sum(len(d["verts"]) for d in data)), flush=True)
    # save summary
    out = []
    for d in data:
        out.append({"idx": d["idx"], "n": d["n"],
                    "edges": [(i, j) for i in range(d["n"]) for j in range(i + 1, d["n"]) if d["A"][i, j]],
                    "phi": d["phi"], "alpha": d["alpha"], "nverts": len(d["verts"]),
                    "w": list(map(float, d["w"]))})
    json.dump(out, open("scratch_enum5_summary.json", "w"), indent=2)
    # cache vertices
    np.savez("scratch_enum5_verts.npz", **{f"v{i}": d["verts"] for i, d in enumerate(data)})
    print("done %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
