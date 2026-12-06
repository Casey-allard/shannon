#!/usr/bin/env python3
"""
Benchmark HiGHS MILP (4,095 box/tube/slab/band cuts + exact 28 slice == 16 + L_{0,0}=rep(k))
on N=115, N=114, and N=112 Case III ((16^7)^4).
"""

import time
from itertools import product

import highspy
import numpy as np


def idx4(a, b, c, d):
    return ((a * 7 + b) * 7 + c) * 7 + d


def build_grid2401():
    rows_verts = []
    rows_rhs = []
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
    return rows_verts, rows_rhs


def enumerate_c7sq_10_reps():
    nbr = [0] * 49
    for r in range(7):
        for c in range(7):
            m = 0
            for dr in (-1, 0, 1):
                for dc in (-1, 0, 1):
                    m |= 1 << (((r + dr) % 7) * 7 + ((c + dc) % 7))
            nbr[r * 7 + c] = m
    all_10 = []

    def dfs(start, rem_k, avail, cur):
        if rem_k == 0:
            all_10.append(cur)
            return
        if avail.bit_count() < rem_k:
            return
        m = avail
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            if v >= start:
                dfs(v + 1, rem_k - 1, avail & ~nbr[v] & ~((1 << (v + 1)) - 1), cur | (1 << v))
            m ^= lsb

    dfs(0, 10, (1 << 49) - 1, 0)
    aut2 = []
    for sr in (1, 6):
        for tr in range(7):
            for sc in (1, 6):
                for tc in range(7):
                    for sw in (0, 1):
                        mp = [0] * 49
                        for v in range(49):
                            r, c = v // 7, v % 7
                            r1, c1 = (sr * r + tr) % 7, (sc * c + tc) % 7
                            if sw:
                                r1, c1 = c1, r1
                            mp[v] = r1 * 7 + c1
                        aut2.append(mp)
    canons = {}
    for mask in all_10:
        pts = [v for v in range(49) if (mask >> v) & 1]
        best = min(sum(1 << mp[v] for v in pts) for mp in aut2)
        canons[best] = canons.get(best, 0) + 1
    return [[v for v in range(49) if (r >> v) & 1] for r in sorted(canons.keys())]


def solve_milp_test(name, rows_verts, rows_rhs, slice_eqs=None, fixed_zeros=(), eq1_groups=(), time_limit=15.0):
    t0 = time.perf_counter()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 8)
    h.setOptionValue("time_limit", time_limit)
    h.setOptionValue("presolve", "on")

    col_lo = np.zeros(2401, dtype=np.float64)
    col_hi = np.ones(2401, dtype=np.float64)
    for v in fixed_zeros:
        col_hi[v] = 0.0

    h.addCols(
        2401,
        np.zeros(2401, dtype=np.float64),
        col_lo,
        col_hi,
        0,
        np.array([], dtype=np.int32),
        np.array([], dtype=np.int32),
        np.array([], dtype=np.float64),
    )
    h.changeColsIntegrality(2401, np.arange(2401, dtype=np.int32), np.full(2401, highspy.HighsVarType.kInteger))

    inf = highspy.kHighsInf
    row_lo = []
    row_hi = []
    starts = []
    idxs = []

    for vs, rhs in zip(rows_verts, rows_rhs):
        starts.append(len(idxs))
        idxs.extend(vs)
        row_lo.append(-inf)
        row_hi.append(float(rhs))

    if slice_eqs is not None:
        for ax, prof in slice_eqs:
            for t, target in enumerate(prof):
                vs = [
                    v for v in range(2401)
                    if (v // [343, 49, 7, 1][ax]) % 7 == t
                ]
                starts.append(len(idxs))
                idxs.extend(vs)
                row_lo.append(float(target))
                row_hi.append(float(target))

    for grp in eq1_groups:
        starts.append(len(idxs))
        idxs.extend(grp)
        row_lo.append(1.0)
        row_hi.append(1.0)

    vals = np.ones(len(idxs), dtype=np.float64)
    h.addRows(
        len(row_lo),
        np.array(row_lo, dtype=np.float64),
        np.array(row_hi, dtype=np.float64),
        len(idxs),
        np.array(starts, dtype=np.int32),
        np.array(idxs, dtype=np.int32),
        vals,
    )
    h.run()
    dt = time.perf_counter() - t0
    info = h.getInfo()
    st = h.modelStatusToString(h.getModelStatus())
    print(f"[HiGHS MILP] {name:30s}: {st:15s} | nodes={info.mip_node_count:6d} dual_bd={info.mip_dual_bound:.4f} | t={dt:.2f}s")


def main():
    rows_verts, rows_rhs = build_grid2401()
    reps = enumerate_c7sq_10_reps()

    # 1. N=115
    solve_milp_test(
        "n115_p115",
        rows_verts,
        rows_rhs,
        slice_eqs=[(0, (16, 17, 16, 17, 16, 17, 16))],
        time_limit=15.0,
    )

    # 2. N=112 Case III (16^7)^4 with rep0, rep1, rep2
    for ri, rp in enumerate(reps):
        rep_set = set(rp)
        f0 = [idx4(a0, a1, v23 // 7, v23 % 7) for a0 in (0, 1) for a1 in (0, 1) for v23 in range(49) if v23 not in rep_set]
        eq1 = [[idx4(a0, a1, v23 // 7, v23 % 7) for a0 in (0, 1) for a1 in (0, 1)] for v23 in rp]
        solve_milp_test(
            f"n112_case3_rep{ri}",
            rows_verts,
            rows_rhs,
            slice_eqs=[(ax, (16,) * 7) for ax in range(4)],
            fixed_zeros=f0,
            eq1_groups=eq1,
            time_limit=15.0,
        )


if __name__ == "__main__":
    main()
