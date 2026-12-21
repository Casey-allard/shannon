"""Bohman-Holzman/Zhu-style coordinate expansion (one coordinate -> two).

For an independent set I subset Z_7^d and a coordinate i, define the
constraint graph G_i on the 7 coordinate values:
  {v,w} in E(G_i)  iff  there exist x,y in I with x_i=v, y_i=w and
  max_{j != i} cyc_dist(x_j,y_j) <= 1.
The expansion replaces coordinate i by a pair (a,b) in Z_7^2 using sets
S_v subset Z_7^2 for each v in Z_7.  The lifted set
  L(I) = { (x_0,...,x_{i-1},a,b,x_{i+1},...,x_{d-1}) : x in I, (a,b) in S_{x_i} }
is independent iff:
  (1) each S_v is independent in C_7^2 (confusability graph on Z_7^2);
  (2) for every edge {v,w} of G_i, S_v union S_w is independent in C_7^2
      (all cross pairs non-confusable).
We solve the exact weighted maximum
  max sum_v n_v |S_v|,  n_v = |{x in I : x_i = v}|
by binary MILP (HiGHS via scipy.optimize.milp) and materialise/verify optima.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_w11 as L


BASE = L.BASE_NUM / L.BASE_DEN


def threshold(d: int) -> int:
    import math
    # least integer M > baseline^d, using exact integers
    lo, hi = 1, 10 ** 9
    while lo < hi:
        mid = (lo + hi) // 2
        if mid * (L.BASE_DEN ** d) > L.BASE_NUM ** d:
            hi = mid
        else:
            lo = mid + 1
    return lo


def build_constraint_graph(d: int, pts: np.ndarray, i: int):
    """Exact G_i by projections and integer box convolution on Z_7^(d-1)."""
    M = pts.shape[0]
    cols = [j for j in range(d) if j != i]
    P = pts[:, cols]
    vv = pts[:, i]
    nv = [int(np.count_nonzero(vv == v)) for v in range(7)]
    shape = (7,) * (d - 1)
    box_counts = []
    for v in range(7):
        a = np.zeros(shape, dtype=np.int32)
        sel = P[vv == v]
        if len(sel):
            a[tuple(sel.T)] = 1
        n = a
        for ax in range(d - 1):
            n = n + np.roll(n, 1, axis=ax) + np.roll(n, -1, axis=ax)
        box_counts.append(n.reshape(-1))
    edges = []
    for v in range(7):
        for w in range(v + 1, 7):
            sel = P[vv == w]
            if len(sel) and nv[v] and nv[w]:
                ii = L.points_to_index(sel, d - 1) if d - 1 > 0 else np.zeros(len(sel), int)
                if np.any(box_counts[v][ii] > 0):
                    edges.append((v, w))
    return nv, edges


def solve_coordinate(nv, edges):
    """Exact MILP for max sum_v n_v |S_v| under cross-independence on edges."""
    pts2 = [(a, b) for a in range(7) for b in range(7)]
    S = 49
    # closed confusability neighbourhood on Z_7^2
    nbr = []
    for s, (a, b) in enumerate(pts2):
        lst = []
        for t, (c, e) in enumerate(pts2):
            da = min(abs(a - c), 7 - abs(a - c))
            db = min(abs(b - e), 7 - abs(b - e))
            if max(da, db) <= 1:
                lst.append(t)
        nbr.append(lst)
    rows, cols, vals = [], [], []
    ub = []
    rid = 0
    # (1) same-v independent constraints (unordered confusable pairs s<t)
    for v in range(7):
        for s in range(S):
            for t in nbr[s]:
                if t > s:
                    rows += [rid, rid]
                    cols += [v * S + s, v * S + t]
                    vals += [1.0, 1.0]
                    ub.append(1.0)
                    rid += 1
    # (2) cross-edge constraints
    for (v, w) in edges:
        for s in range(S):
            for t in nbr[s]:
                rows += [rid, rid]
                cols += [v * S + s, w * S + t]
                vals += [1.0, 1.0]
                ub.append(1.0)
                rid += 1
    A = sp.coo_matrix((vals, (rows, cols)), shape=(rid, 7 * S)).tocsr()
    c = np.zeros(7 * S)
    for v in range(7):
        c[v * S:(v + 1) * S] = -float(nv[v])
    res = milp(
        c=c,
        integrality=np.ones(7 * S),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.asarray(ub)),
        options={"mip_rel_gap": 0.0},
    )
    if not res.success:
        raise RuntimeError(f"MILP failed: {res.message}")
    z = np.rint(res.x).astype(int)
    assert np.allclose(res.x, z)
    sets = {}
    for v in range(7):
        sets[v] = [pts2[s] for s in range(S) if z[v * S + s] == 1]
    obj = int(round(-res.fun))
    exact_obj = sum(nv[v] * len(sets[v]) for v in range(7))
    assert obj == exact_obj
    return {
        "milp_status": int(res.status),
        "milp_message": str(res.message),
        "lp_objective_neg": float(res.mip_dual_bound)
        if hasattr(res, "mip_dual_bound")
        else None,
        "objective": exact_obj,
        "S_v_sizes": [len(sets[v]) for v in range(7)],
        "S_v": {str(v): [list(p) for p in sets[v]] for v in range(7)},
    }


def lift_points(pts: np.ndarray, i: int, sets: dict):
    out = []
    for x in pts:
        v = int(x[i])
        for a, b in sets[v]:
            y = list(map(int, x[:i])) + [int(a), int(b)] + list(map(int, x[i + 1:]))
            out.append(y)
    return out


def verify_expansion_algebraic(pts, i, sets):
    """Exact structural check in Z_7^2 + fiber bookkeeping (no lifted materialisation)."""
    S = {int(v): [(int(a), int(b)) for a, b in val] for v, val in sets.items()}
    # each S_v independent
    for v, sv in S.items():
        for a in range(len(sv)):
            for b in range(a + 1, len(sv)):
                x, y = sv[a], sv[b]
                da = min(abs(x[0] - y[0]), 7 - abs(x[0] - y[0]))
                db = min(abs(x[1] - y[1]), 7 - abs(x[1] - y[1]))
                if max(da, db) <= 1:
                    return False, ("same_v_conflict", v, x, y)
    # cross edges from computed constraint graph
    nv, edges = build_constraint_graph(pts.shape[1], np.asarray(pts), i)
    for v, w in edges:
        for x in S.get(v, []):
            for y in S.get(w, []):
                da = min(abs(x[0] - y[0]), 7 - abs(x[0] - y[0]))
                db = min(abs(x[1] - y[1]), 7 - abs(x[1] - y[1]))
                if max(da, db) <= 1:
                    return False, ("cross_conflict", v, w, x, y)
    # uniqueness of lifted words
    lifted = lift_points(np.asarray(pts), i, sets)
    if len(lifted) != len({tuple(t) for t in lifted}):
        return False, ("duplicate_lifted",)
    return True, ("ok",)


def direct_chebyshev_ok(lifted, dnew, chunk=64):
    A = np.asarray(lifted, dtype=np.int16)
    M = A.shape[0]
    bad = 0
    min_d = 7
    for s in range(0, M, chunk):
        e = min(M, s + chunk)
        diff = np.abs(A[s:e, None, :].astype(np.int16) - A[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=2)
        cheb[np.arange(e - s), np.arange(s, e)] = 7
        bad += int(np.count_nonzero(cheb <= 1))
        min_d = min(min_d, int(cheb.min()))
    return bad == 0, bad, min_d


def box_conv_check(lifted, dnew):
    # only if table fits in memory (dnew <= 9 -> 40M int32 = 160MB)
    counts = L.neighbor_counts_separable(lifted, dnew)
    idx = L.points_to_index(lifted, dnew)
    vals = counts[idx]
    return bool(np.all(vals == 1)), int(vals.min()), int(vals.max())


def main():
    out = {}
    for d in (4, 5, 6, 7, 8):
        pts = np.asarray(L.load_seed(d), dtype=np.int64)
        M = pts.shape[0]
        th = threshold(d + 1)
        per_coord = []
        best = None
        for i in range(d):
            t0 = time.time()
            nv, edges = build_constraint_graph(d, pts, i)
            sol = solve_coordinate(nv, edges)
            entry = {
                "coordinate": i,
                "n_v": nv,
                "constraint_edges": [list(e) for e in edges],
                "constraint_degrees": [sum(1 for e in edges if v in e) for v in range(7)],
                "expansion_size": sol["objective"],
                "S_v_sizes": sol["S_v_sizes"],
                "S_v": sol["S_v"],
                "milp_status": sol["milp_status"],
                "milp_message": sol["milp_message"],
                "factor_vs_seed": sol["objective"] / M,
                "elapsed_sec": round(time.time() - t0, 3),
            }
            ok, why = verify_expansion_algebraic(pts, i, sol["S_v"])
            entry["algebraic_verify"] = ok
            entry["algebraic_verify_detail"] = str(why)
            per_coord.append(entry)
            if best is None or entry["expansion_size"] > best["expansion_size"]:
                best = entry
            print(
                f"d={d} i={i} G_i_edges={len(edges)} n_v={nv} "
                f"opt={entry['expansion_size']} S_sizes={entry['S_v_sizes']} "
                f"factor={entry['factor_vs_seed']:.4f} algebraic={ok} "
                f"t={entry['elapsed_sec']}s",
                flush=True,
            )
        out[str(d)] = {
            "d": d,
            "M": M,
            "coordinate_expansions": per_coord,
            "best_expansion_size_at_d_plus_1": max(e["expansion_size"] for e in per_coord),
            "threshold_d_plus_1": th,
            "simple_product_size_3M": 3 * M,
            "threshold_factor_over_M": th / M,
        }
        print(
            f"   d={d} best={out[str(d)]['best_expansion_size_at_d_plus_1']} "
            f"threshold(d+1)={th} 3M={3*M} ratio_to_M={out[str(d)]['best_expansion_size_at_d_plus_1']/M:.4f} "
            f"need>{th/M:.4f}",
            flush=True,
        )
    agent = L.AGENT_DIR
    (agent / "expansion_blowup_output.json").write_text(json.dumps(out, indent=2))
    print("wrote expansion_blowup_output.json")


if __name__ == "__main__":
    main()
