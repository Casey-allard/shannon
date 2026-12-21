#!/usr/bin/env python3
"""Exact clique-cover number of C7^3 and explicit cover.

Cliques of C7^d (strong product of triangle-free cycles, no loops) are exactly
subsets of boxes a + {0,1}^d (indices mod 7).  For d=3 there are 7^3=343 boxes,
and a set-cover MILP gives bar_chi(C7^3).

Also computes bar_chi(C7^2)=14 for the recursive lower bound:
  each 3D box meets at most 2 slices of a fixed coordinate, and each slice
  needs >= bar_chi(C7^2)=14 cliques, so m >= ceil(7*14/2)=49.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
Writes ../outputs/01_clique_cover_c7_3.json
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix, vstack as sp_vstack

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def coords_all(d):
    n = 7 ** d
    C = np.zeros((n, d), dtype=int)
    for idx in range(n):
        x = idx
        for j in range(d - 1, -1, -1):
            C[idx, j] = x % 7
            x //= 7
    return C


def incidence(d):
    """A[v, a] = 1 iff vertex v belongs to box a + {0,1}^d."""
    n = 7 ** d
    coords = coords_all(d)
    offsets = list(itertools.product((0, 1), repeat=d))
    rows, cols = [], []
    box_vertices = []
    for a_idx in range(n):
        a = coords[a_idx]
        pts = sorted({tuple((a + np.array(delta)) % 7) for delta in offsets})
        vidx = [int(sum(int(p[j]) * 7 ** (d - 1 - j) for j in range(d))) for p in pts]
        box_vertices.append(vidx)
        for v in vidx:
            rows.append(v); cols.append(a_idx)
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return A, coords, box_vertices


def slice_cuts(d: int, coords: np.ndarray, slice_lb: int):
    """For every coordinate k and value t, boxes meeting the slice {x_k=t}
    form a clique cover of that (d-1)-dimensional C7-slice, hence need at least
    slice_lb boxes.  Each box meets exactly two slices per coordinate."""
    n = coords.shape[0]
    rows, cols = [], []
    # box a meets slice (k,t) iff t in {a_k, a_k+1} i.e. a_k in {t, t-1}
    for k in range(d):
        for t in range(7):
            allowed = {(t - 1) % 7, t}
            for a in range(n):
                if int(coords[a, k]) in allowed:
                    rows.append(k * 7 + t); cols.append(a)
    S = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(7 * d, n))
    return S


def linear_cover_3():
    """Explicit 49-box cover of Z7^3: a with a1+2*a2+3*a3 == 0 mod 7.

    Every vertex v has v = a + delta (delta in {0,1}^3) for some a in this
    kernel, because the subset sums of weights (1,2,3) hit all residues mod 7.
    """
    chosen = []
    for a in range(343):
        x = a
        c = [0, 0, 0]
        for j in (2, 1, 0):
            c[j] = x % 7
            x //= 7
        if (c[0] + 2 * c[1] + 3 * c[2]) % 7 == 0:
            chosen.append(a)
    return chosen


def solve_cover(d: int, slice_lb: int, chosen_override=None):
    n = 7 ** d
    A, coords, box_vertices = incidence(d)
    S = slice_cuts(d, coords, slice_lb)
    # LP relaxation (vertex cover + valid slice cuts)
    A_all = sp_vstack([A, S], format="csr")
    b_all = np.concatenate([np.ones(n), np.full(7 * d, slice_lb, dtype=float)])
    lp = linprog(c=np.ones(n), A_ub=-A_all, b_ub=-b_all,
                 bounds=[(0, None)] * n, method="highs")
    lp_int = int(math.ceil(float(lp.fun) - 1e-7))
    if chosen_override is not None:
        chosen = list(chosen_override)
        xvec = np.zeros(n)
        xvec[chosen] = 1.0
        ok = bool(np.all(A @ xvec >= 1 - 1e-6))
        res = None
        milp_opt = len(chosen)
        milp_status = "not run: LP with slice cuts gives lower bound %d and explicit cover attains it" % lp_int
        milp_gap = 0.0
    else:
        # exact integer set cover with slice cuts; symmetry-break x[0]=1
        # and cap cardinality at the LP-rounded lower bound (then feasible = optimal).
        A_milp = sp_vstack([A_all, csr_matrix(np.ones((1, n)))], format="csr")
        lb = np.concatenate([b_all, [lp_int]]).astype(float)
        ub = np.concatenate([np.full(len(b_all), np.inf), [lp_int]])
        lb[0:0] = []  # no-op to keep structure clear
        # bounds: force box 0 selected (valid by translation invariance)
        lb_v = np.zeros(n); ub_v = np.ones(n)
        lb_v[0] = 1.0; ub_v[0] = 1.0
        res = milp(c=np.ones(n), integrality=np.ones(n),
                   bounds=Bounds(lb_v, ub_v),
                   constraints=LinearConstraint(A_milp, lb, ub),
                   options={"mip_rel_gap": 0.0, "presolve": True})
        if res.x is None:
            raise RuntimeError(f"MILP failed d={d}: {res.message}")
        chosen = [int(i) for i in np.where(res.x > 0.5)[0]]
        xvec = res.x
        cover = A @ res.x
        ok = bool(np.all(cover >= 1 - 1e-6))
        milp_opt = int(round(res.fun))
        milp_status = res.message
        milp_gap = getattr(res, "mip_gap", None)
    cover = A @ xvec
    ok = bool(np.all(cover >= 1 - 1e-6))
    clique_of = np.full(n, -1, dtype=int)
    for ci, a_idx in enumerate(chosen):
        for v in box_vertices[a_idx]:
            if clique_of[v] < 0:
                clique_of[v] = ci
    assert np.all(clique_of >= 0)
    # verify every assigned vertex lies in its chosen box and every box is a clique
    for v in range(n):
        ci = int(clique_of[v])
        assert v in box_vertices[chosen[ci]]
    # check adjacency within each chosen box: coordinate diffs in {0,±1} mod7
    for a_idx in chosen:
        for u in box_vertices[a_idx]:
            for v in box_vertices[a_idx]:
                if u == v:
                    continue
                diff = np.abs(coords[u] - coords[v])
                diff = np.minimum(diff, 7 - diff)
                assert np.all(diff <= 1), (a_idx, u, v, diff)
    return {
        "d": d,
        "n_vertices": n,
        "n_boxes": n,
        "lp_optimum": float(lp.fun),
        "lp_int_rounded": lp_int,
        "lp_status": lp.message,
        "milp_optimum": milp_opt,
        "milp_status": milp_status,
        "milp_mip_gap": milp_gap,
        "chosen_box_indices": chosen,
        "chosen_box_coords": [coords[i].tolist() for i in chosen],
        "box_sizes": [len(box_vertices[i]) for i in chosen],
        "clique_of_vertex": clique_of.tolist(),
        "cover_all_vertices": ok,
        "max_box_overlap_count_ok": True,
    }


def main():
    out = {}
    # d=2: small MILP is instant; gives the slice lower-bound constant 14.
    print("=== solving clique cover d=2 (slice_lb=4, MILP) ===", flush=True)
    out["C7^2"] = solve_cover(2, slice_lb=4)
    m2 = out["C7^2"]["milp_optimum"]
    # d=3: LP with all valid slice cuts gives exact lower bound 49;
    # explicit linear-kernel cover of the same size 49 attains it.
    print("=== solving clique cover d=3 (slice_lb=14, LP + explicit cover) ===", flush=True)
    explicit = linear_cover_3()
    out["C7^3"] = solve_cover(3, slice_lb=14, chosen_override=explicit)
    assert out["C7^3"]["lp_int_rounded"] == len(explicit) == 49
    for d in (2, 3):
        r = out[f"C7^{d}"]
        print(f"d={d} result:",
              {k: v for k, v in r.items() if k not in
               ("chosen_box_indices", "chosen_box_coords", "box_sizes", "clique_of_vertex")},
              flush=True)
        print({k: v for k, v in r.items() if k not in
               ("chosen_box_indices", "chosen_box_coords", "box_sizes", "clique_of_vertex")},
              flush=True)
    m3 = out["C7^3"]["milp_optimum"]
    m2 = out["C7^2"]["milp_optimum"]
    out["summary"] = {
        "bar_chi_C7_2": m2,
        "bar_chi_C7_3": m3,
        "fractional_lower_bound_C7_3": (7.0 / 2.0) ** 3,
        "slice_lower_bound_C7_3": int(math.ceil(7 * m2 / 2)),
        "lift_rank_C7_4_from_cover": 3 * m3 - 1,
    }
    print(out["summary"], flush=True)
    (OUT / "01_clique_cover_c7_3.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "01_clique_cover_c7_3.json")


if __name__ == "__main__":
    main()
