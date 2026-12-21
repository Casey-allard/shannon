#!/usr/bin/env python3
"""Round-2 step 2: exact allowed-layer-shear / fibre-translation twist
classification for the 134753 canonical-PS witness, in both orientations:
  primal  (x,y) -> (x, y + phi(x))
  dual    (x,y) -> (x + psi(y), y)

Uses common.analyse (exact 5-axis mod-7 numpy rolls) and additionally solves
the component CSP: each zero-forced component has one value in Z7^5, and edges
between components restrict differences to the allowed set.  We report
whether any nonconstant solution exists and, if so, enumerate a basis.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 02_canonical_twist_constraints.py
"""
import json
import time
from pathlib import Path

import numpy as np

import r2data
import common

HERE = Path(__file__).resolve().parent
ZERO = (0, 0, 0, 0, 0)


def rank_mod7(vectors):
    rows = [list(v) for v in vectors]
    rank = 0
    for col in range(5):
        piv = None
        for r in range(rank, len(rows)):
            if rows[r][col] % 7:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        inv = pow(rows[rank][col], -1, 7)
        rows[rank] = [(v * inv) % 7 for v in rows[rank]]
        for r in range(len(rows)):
            if r != rank and rows[r][col]:
                f = rows[r][col]
                rows[r] = [(rows[r][c] - f * rows[rank][c]) % 7 for c in range(5)]
        rank += 1
        if rank == 5:
            break
    return rank


def solve_csp(res):
    """Zero-forced components + edge allowed sets -> report nonconstant
    solutions of the difference CSP."""
    names = res["names"]
    # components over all support keys (isolated nodes too)
    allkeys = sorted(res["cls_of"].keys())
    adj = {k: set() for k in allkeys}
    for k, vs in res["adj"].items():
        adj.setdefault(k, set()).update(vs)
    seen = set()
    comps = []
    for v in allkeys:
        if v in seen:
            continue
        st = [v]
        seen.add(v)
        comp = []
        while st:
            u = st.pop()
            comp.append(u)
            for w in adj.get(u, ()):
                if w not in seen:
                    seen.add(w)
                    st.append(w)
        comps.append(comp)
    comp_of = {}
    for ci, c in enumerate(comps):
        for k in c:
            comp_of[k] = ci
    # collect allowed sets for edges between distinct components
    pair_allowed = {}  # (ci,cj) ci<->cj -> list of bool arrays with orientation
    # orientation: for edge (u in class a, v in class b), s = phi(v)-phi(u) in allowed[(a,b)]
    for (a, b), pairs in res["edge_pairs"].items():
        al = res["allowed"][(a, b)]
        for (u, v) in pairs:
            cu, cv = comp_of[u], comp_of[v]
            if cu == cv:
                continue
            key = (cu, cv)
            pair_allowed.setdefault(key, []).append((al, u, v))
    # For each unordered component pair, intersect constraints on comp value diff.
    # We only support the common case where all edges between the same component
    # pair reduce to one allowed set (they do here: all class pairs have fixed D).
    pair_diff = {}
    for (cu, cv), lst in pair_allowed.items():
        inter = None
        for al, u, v in lst:
            # constraint phi(v)-phi(u) in al. With component values A=phi(comp cu),
            # B=phi(comp cv): B-A in al (if u in cu, v in cv).
            inter = al.copy() if inter is None else (inter & al)
        pair_diff[(cu, cv)] = inter
    # check antisymmetry consistency: for reverse orientation diff is negated
    info = {
        "n_components": len(comps),
        "component_sizes": sorted([len(c) for c in comps], reverse=True),
        "intercomponent_allowed_sizes": {f"{cu}-{cv}": int(mat.sum()) for (cu, cv), mat in pair_diff.items()},
    }
    if len(comps) == 1:
        info["only_constant"] = True
        info["nonconstant_solution"] = False
        return info
    # solve values with comp 0 fixed to ZERO by propagation / brute force over
    # small domains: domain[ci] starts as all 16807 possible 5-tuples,
    # constrained by pair_diff[(0,ci)] (or reverse).
    ZERO_PROB = None
    domains = {}
    for ci in range(len(comps)):
        domains[ci] = None  # None = all
    # use pair constraints relative to comp 0 if present
    # Build an undirected constraint list: (ci,cj, mat) meaning value[cj]-value[ci] in mat
    und = []
    for (cu, cv), mat in pair_diff.items():
        und.append((cu, cv, mat))
        # reverse: value[cu]-value[cv] in -mat
        rev = np.zeros_like(mat)
        for row in np.argwhere(mat):
            rev[tuple((-int(v)) % 7 for v in row)] = True
        und.append((cv, cu, rev))
    # arc consistency over domains (arrays of allowed 5-tuples indices, compact)
    # represent domain as bool array over Z7^5 encoded in base7 (digits order 0..4)
    def enc(t):
        return int(t[0] + 7 * t[1] + 49 * t[2] + 343 * t[3] + 2401 * t[4])

    def dec_idx(e):
        return tuple((e // 7 ** i) % 7 for i in range(5))

    # start domains: if edge (0,ci) exists, restrict; else full
    dom = [np.ones((7, 7, 7, 7, 7), dtype=bool) for _ in range(len(comps))]
    dom[0] = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    dom[0][ZERO] = True

    def shift_mask(mat, by, sign):
        # {x : x - by in mat} etc; returns bool array over value of neighbor
        out = np.zeros((7, 7, 7, 7, 7), dtype=bool)
        for row in np.argwhere(mat):
            row = tuple(int(v) for v in row)
            # neighbour value = base + sign*row
            nv = tuple((by[i] + sign * row[i]) % 7 for i in range(5))
            out[nv] = True
        return out

    changed = True
    it = 0
    while changed and it < 50:
        changed = False
        it += 1
        for ci in range(len(comps)):
            newdom = dom[ci].copy()
            for (cu, cv, mat) in und:
                if cv != ci:
                    continue
                # value[ci]-value[cu] in mat; for each value of cu in dom[cu]
                # allowed values for ci = union over u in dom[cu] of u + mat
                acc = np.zeros((7, 7, 7, 7, 7), dtype=bool)
                for urow in np.argwhere(dom[cu]):
                    u = tuple(int(v) for v in urow)
                    for mrow in np.argwhere(mat):
                        mv = tuple(int(v) for v in mrow)
                        nv = tuple((u[i] + mv[i]) % 7 for i in range(5))
                        acc[nv] = True
                newdom &= acc
            if not np.array_equal(newdom, dom[ci]):
                changed = True
                dom[ci] = newdom
    sizes = [int(d.sum()) for d in dom]
    info["arc_consistent_domain_sizes"] = sizes
    # If any domain nonzero besides comp0 => nonconstant solution exists
    nonconst = any(sizes[ci] > 0 and ci != 0 for ci in range(len(comps)))
    info["only_constant"] = not nonconst
    info["nonconstant_solution"] = bool(nonconst)
    if nonconst:
        info["domains"] = {str(ci): [list(map(int, r)) for r in np.argwhere(dom[ci])][:50]
                           for ci in range(len(comps))}
    return info


def analyse_orientation(fib, label):
    print("=== orientation", label, "support size", len(fib))
    res = common.analyse(fib, verbose=True)
    names = res["names"]
    info = {
        "support_size": len(fib),
        "classes": {n: {"outer_size": len(res["cls_keys"][n]),
                        "fibre_size": len(res["cls_fib"][n]),
                        "sample_outer": [list(x) for x in sorted(res["cls_keys"][n])[:2]],
                        "sample_fibre": [list(x) for x in sorted(res["cls_fib"][n])[:3]]}
                    for n in names},
        "edge_counts": {f"{a}-{b}": len(p) for (a, b), p in res["edge_pairs"].items()},
        "allowed_counts": {f"{a}-{b}": int(al.sum()) for (a, b), al in res["allowed"].items()},
        "zero_only_pairs": [list(p) for p in res["zero_pairs"]],
    }
    # affine span rank of outer support
    keys = sorted(fib.keys())
    base = keys[0]
    diffs = [tuple((p[i] - base[i]) % 7 for i in range(5)) for p in keys[1:]]
    info["affine_span_rank_over_F7"] = rank_mod7(diffs)
    info.update(solve_csp(res))
    print("CSP result:", {k: info[k] for k in info if k in
                          ("n_components", "component_sizes", "intercomponent_allowed_sizes",
                           "arc_consistent_domain_sizes", "only_constant", "nonconstant_solution",
                           "affine_span_rank_over_F7")})
    return info, res


def main():
    t0 = time.time()
    w, pts = r2data.load_witness()
    fib_x = r2data.fibres_over(pts, outer=0)
    fib_y = r2data.fibres_over(pts, outer=1)
    out = {"M": len(pts)}
    info_x, res_x = analyse_orientation(fib_x, "primal (x,y)->(x,y+phi(x))")
    info_y, res_y = analyse_orientation(fib_y, "dual (x,y)->(x+psi(y),y)")
    out["primal"] = info_x
    out["dual"] = info_y
    out["seconds"] = round(time.time() - t0, 1)
    with open(HERE / "02_canonical_twist_constraints.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    print("wrote 02_canonical_twist_constraints.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
