#!/usr/bin/env python3
"""
Exact forensic dissection of 4D Grid2401 LP & Integer Farkas duals on C_7^4:
1. Measures contribution of each cut hierarchy (k=1 bands, k=2 slabs, k=3 tubes, k=4 16-boxes)
   on F_2 (2 slices fixed) and F_3 (3 slices fixed) for both 33-bands (16/17) and 32-bands (16/16).
2. Inspects why unsplit B_0 sits at 115.0 while binary F_2 drops to ~107-113 and F_3 drops to ~104-108!
3. Also inspects the 1,016 33-orbits and their 3D 10-band / 2-slice window rigidity.
"""

import json
import time
from collections import Counter
from itertools import product

import highspy
import numpy as np


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_grid2401():
    rows_verts = []
    rows_rhs = []
    rows_k = []
    b_by_k = {1: 33, 2: 10, 3: 3, 4: 1}
    for k in range(1, 5):
        b = b_by_k[k]
        for mask in range(1, 16):
            if mask.bit_count() != k:
                continue
            axes = [a for a in range(4) if (mask >> a) & 1]
            for st_tup in product(range(7), repeat=k):
                st = [0, 0, 0, 0]
                for i, ax in enumerate(axes):
                    st[ax] = st_tup[i]
                ranges = [
                    [(st[a] + d) % 7 for d in range(2)] if ((mask >> a) & 1) else list(range(7))
                    for a in range(4)
                ]
                verts = [idx4(a, b0, c, d) for a, b0, c, d in product(*ranges)]
                rows_verts.append(verts)
                rows_rhs.append(b)
                rows_k.append(k)
    assert len(rows_verts) == 4095
    col_rows = [[] for _ in range(2401)]
    for ri, vs in enumerate(rows_verts):
        for v in vs:
            col_rows[v].append(ri)
    for v in range(2401):
        assert len(col_rows[v]) == 80
    return rows_verts, np.array(rows_rhs, dtype=np.float64), np.array(rows_k, dtype=np.int32), col_rows


def build_nbr4():
    nbr = []
    for v in range(2401):
        a, b, c, d = v // 343, (v % 343) // 49, (v % 49) // 7, v % 7
        s = []
        for da, db, dc, dd in product([-1, 0, 1], repeat=4):
            s.append(idx4((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7))
        nbr.append(s)
    return nbr


def load_33_orbits():
    orbs = []
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid, stab, sz = int(parts[0]), int(parts[1]), int(parts[2])
            pts = []
            for z in range(7):
                m = int(parts[3 + z], 16)
                for b in range(49):
                    if (m >> b) & 1:
                        pts.append(z * 49 + b)
            assert len(pts) == 33
            orbs.append((oid, stab, sz, pts))
    assert len(orbs) == 1016
    return orbs


def solve_farkas_lp(rows_verts, rows_rhs, rows_k, col_rows, nbr4, fixed_F, max_k=4, slice_cap=None):
    forb = np.zeros(2401, dtype=bool)
    slice_fixed = [0] * 7
    for v in fixed_F:
        slice_fixed[v // 343] += 1
        for u in nbr4[v]:
            forb[u] = True
    b_res = rows_rhs.copy()
    for v in fixed_F:
        for r in col_rows[v]:
            b_res[r] -= 1.0
    active = np.flatnonzero(~forb)
    nc = int(active.size)

    keep_rows = np.flatnonzero(rows_k <= max_k)
    row_remap = np.full(4095, -1, dtype=np.int32)
    row_remap[keep_rows] = np.arange(len(keep_rows), dtype=np.int32)
    nrows = len(keep_rows) + (7 if slice_cap is not None else 0)

    row_hi = np.empty(nrows, dtype=np.float64)
    row_hi[: len(keep_rows)] = b_res[keep_rows]
    if slice_cap is not None:
        for t in range(7):
            row_hi[len(keep_rows) + t] = float(slice_cap - slice_fixed[t])

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("parallel", "off")
    h.setOptionValue("solver", "ipm")
    h.changeObjectiveSense(highspy.ObjSense.kMaximize)
    inf = highspy.kHighsInf
    h.addRows(nrows, np.full(nrows, -inf), row_hi, 0, np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([], dtype=np.float64))

    a_start = []
    a_idx = []
    for v in active:
        a_start.append(len(a_idx))
        for r in col_rows[int(v)]:
            mr = int(row_remap[r])
            if mr >= 0:
                a_idx.append(mr)
        if slice_cap is not None:
            a_idx.append(len(keep_rows) + int(v) // 343)
    nnz = len(a_idx)
    h.addCols(
        nc,
        np.ones(nc, dtype=np.float64),
        np.zeros(nc, dtype=np.float64),
        np.ones(nc, dtype=np.float64),
        nnz,
        np.array(a_start, dtype=np.int32),
        np.array(a_idx, dtype=np.int32),
        np.ones(nnz, dtype=np.float64),
    )
    h.run()
    sol = h.getSolution()
    lp_val = len(fixed_F) + float(np.sum(sol.col_value))
    rd = np.maximum(0.0, np.array(sol.row_dual, dtype=np.float64))

    # Breakdown of dual contribution by cut level k=1..4 and residual active cols
    dual_by_k = {1: 0.0, 2: 0.0, 3: 0.0, 4: 0.0, "slice": 0.0}
    y_count_by_k = {1: 0, 2: 0, 3: 0, 4: 0, "slice": 0}
    for li, gr in enumerate(keep_rows):
        if rd[li] > 1e-9:
            k = int(rows_k[gr])
            dual_by_k[k] += float(rd[li] * row_hi[li])
            y_count_by_k[k] += 1
    if slice_cap is not None:
        for t in range(7):
            li = len(keep_rows) + t
            if rd[li] > 1e-9:
                dual_by_k["slice"] += float(rd[li] * row_hi[li])
                y_count_by_k["slice"] += 1

    # Reduced slack sum_{v active} max(0, 1 - (A^T y)_v)
    W = np.zeros(2401, dtype=np.float64)
    for li, gr in enumerate(keep_rows):
        if rd[li] > 1e-9:
            W[rows_verts[gr]] += rd[li]
    if slice_cap is not None:
        for t in range(7):
            li = len(keep_rows) + t
            if rd[li] > 1e-9:
                W[t * 343 : (t + 1) * 343] += rd[li]
    res_slack = float(np.sum(np.maximum(0.0, 1.0 - W[active])))

    return {
        "lp_val": lp_val,
        "fixed_len": len(fixed_F),
        "active_verts": nc,
        "dual_by_k": {str(k): round(v, 4) for k, v in dual_by_k.items()},
        "y_nnz_by_k": {str(k): v for k, v in y_count_by_k.items()},
        "residual_col_slack": round(res_slack, 4),
    }


def main():
    rows_verts, rows_rhs, rows_k, col_rows = build_grid2401()
    nbr4 = build_nbr4()
    orbs = load_33_orbits()

    # Orbit 206 mask 0xe4ccd6ac (used in AlphaC7Quad.lean)
    oid206, stab206, _, pts206 = orbs[206]
    mask206 = 0xE4CCD6AC
    S0_206 = [pts206[i] for i in range(33) if not ((mask206 >> i) & 1)]
    S1_206 = [pts206[i] for i in range(33) if ((mask206 >> i) & 1)]
    F2_206 = S0_206 + [343 + v for v in S1_206]
    F3_206 = F2_206 + [686 + v for v in S0_206]

    # Also Orbit 467 (|Stab|=6, max symmetry) and Orbit 0, split into 16/17 via alternating pts
    # Wait: let's test both valid-looking splits and simple splits, plus 32-band (16/16)
    S0_467 = orbs[467][3][0::2]  # 17 pts
    S1_467 = orbs[467][3][1::2]  # 16 pts
    F2_467 = S1_467 + [343 + v for v in S0_467]
    F3_467 = F2_467 + [686 + v for v in S1_467]

    # 32-band (16/16) from orb206 minus 1 pt
    pts32 = pts206[:-1]
    A0_32 = pts32[0::2]
    A1_32 = pts32[1::2]
    F2_32 = A0_32 + [343 + v for v in A1_32]
    F3_32 = F2_32 + [686 + v for v in A0_32]

    cases = [
        ("unanchored", []),
        ("orb206_F2_16_17", F2_206),
        ("orb206_F3_16_17_16", F3_206),
        ("orb467_F2_16_17", F2_467),
        ("orb467_F3_16_17_16", F3_467),
        ("orb206_32band_F2_16_16", F2_32),
        ("orb206_32band_F3_16_16_16", F3_32),
    ]

    summary = {}
    for cname, F in cases:
        print(f"\n=== {cname} (|F|={len(F)}) ===")
        c_res = {}
        for mk in (1, 2, 3, 4):
            r = solve_farkas_lp(rows_verts, rows_rhs, rows_k, col_rows, nbr4, F, max_k=mk)
            c_res[f"max_k={mk}"] = r
            print(f"  max_k<={mk}: LP={r['lp_val']:.4f} | active={r['active_verts']:4d} | dual_by_k={r['dual_by_k']} | res_slack={r['residual_col_slack']}")
        if "32band" in cname:
            r16 = solve_farkas_lp(rows_verts, rows_rhs, rows_k, col_rows, nbr4, F, max_k=4, slice_cap=16)
            c_res["max_k=4_slice16"] = r16
            print(f"  max_k<=4+s16: LP={r16['lp_val']:.4f} | dual_by_k={r16['dual_by_k']} | res_slack={r16['residual_col_slack']}")
        summary[cname] = c_res

    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_c_d4_forensics/farkas_anatomy.json", "w") as f:
        json.dump(summary, f, indent=2)


if __name__ == "__main__":
    main()
