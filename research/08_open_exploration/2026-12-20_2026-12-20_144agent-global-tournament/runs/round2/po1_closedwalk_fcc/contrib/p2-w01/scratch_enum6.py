#!/usr/bin/env python3
"""Generate all unlabeled n=6 graphs by vertex extension from n=5 and enumerate C(G) vertices."""
from __future__ import annotations
import itertools, time, json, sys
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection
import importlib.util
spec = importlib.util.spec_from_file_location("sv", "scratch_vertices.py")
sv = importlib.util.module_from_spec(spec); spec.loader.exec_module(sv)


def hsi_vertices(rows, rhs):
    rows = np.asarray(rows, float); rhs = np.asarray(rhs, float)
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
    V = hi.intersections.copy()
    V[np.abs(V) < 1e-9] = 0.0
    out = []
    for v in V:
        if not any(np.allclose(v, u, atol=1e-7) for u in out):
            out.append(v)
    return np.array(out)


def phi_lp(rows, rhs, n):
    rows = np.asarray(rows, float); rhs = np.asarray(rhs, float)
    c = np.zeros(n + 1); c[-1] = -1
    A = np.vstack([np.hstack([rows, np.zeros((rows.shape[0], 1))]),
                   np.hstack([-np.eye(n), np.ones((n, 1))])])
    b = np.concatenate([rhs, np.zeros(n)])
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(0, None)] * n + [(0, None)], method="highs")
    if not res.success:
        raise RuntimeError("phi " + res.message)
    return 1.0 / res.x[-1]


def canon(n, A):
    # bitstring canonical form over all permutations
    best = None
    for p in itertools.permutations(range(n)):
        val = 0
        for i in range(n):
            pi = p[i]
            for j in range(i + 1, n):
                val = (val << 1) | int(bool(A[pi, p[j]]))
        if best is None or val < best:
            best = val
    return best


def unlabeled6():
    g5 = sv.all_unlabeled(5)
    seen = {}
    for n, A5 in g5:
        if n != 5:
            continue
        for mask in range(32):
            A = np.zeros((6, 6), dtype=bool)
            A[:5, :5] = A5
            for v in range(5):
                if (mask >> v) & 1:
                    A[v, 5] = A[5, v] = True
            c = canon(6, A)
            if c not in seen:
                seen[c] = A
    return [(6, seen[c]) for c in sorted(seen)]


def main():
    t0 = time.time()
    graphs = unlabeled6()
    print("unlabeled n=6:", len(graphs), "gen time %.2f" % (time.time() - t0), flush=True)
    data = []
    for idx, (n, A) in enumerate(graphs):
        t1 = time.time()
        rows, rhs, w, cliques, qv, mis = sv.corner_hrep(A)
        V = hsi_vertices(rows, rhs)
        phi = phi_lp(rows, rhs, n)
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        data.append({"idx": idx, "n": n, "A": A, "w": w, "verts": V, "phi": phi,
                     "alpha": sv.alpha_milp(A), "ncons": len(rhs)})
        print("idx %3d edges%s |V|=%-4d phi=%.6f alpha=%d cons=%d  t=%.2f" %
              (idx, edges, len(V), phi, data[-1]["alpha"], len(rhs), time.time() - t1), flush=True)
    print("enum time %.2f verts %d" % (time.time() - t0, sum(len(d["verts"]) for d in data)), flush=True)
    np.savez("scratch_enum6_verts.npz", **{f"v{i}": d["verts"] for i, d in enumerate(data)})
    out = [{"idx": d["idx"], "edges": [(i, j) for i in range(6) for j in range(i + 1, 6) if d["A"][i, j]],
            "phi": d["phi"], "alpha": d["alpha"], "nverts": len(d["verts"]), "w": list(map(float, d["w"]))}
           for d in data]
    with open("scratch_enum6_summary.json", "w") as f:
        json.dump(out, f, indent=2)
    print("done %.2fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
