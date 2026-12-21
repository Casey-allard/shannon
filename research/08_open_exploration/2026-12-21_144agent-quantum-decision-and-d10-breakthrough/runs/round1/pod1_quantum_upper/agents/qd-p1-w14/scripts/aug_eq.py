#!/usr/bin/env python3
"""Exact augmented equality rows for the m=11 K lift (old 53 + 552 zeros + sum rules)."""
from __future__ import annotations
import math
import numpy as np


def build_rows(CL, m=11):
    N = 49
    orb = CL.build_orbits(m)
    layout = CL.build_layout(m, orb)
    n = layout["npar"]; nold = layout["nold"]
    offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
    msg = orb["msg"]; vert = orb["vert"]
    orbX = orb["orbX"]; orbTE = orb["orbTE"]
    E_param = layout["E_param"]; T_param = layout["T_param"]
    t_zero = orb["t_zero"]; e_zero = orb["e_zero"]
    M = orb["M"]; VERTICES = CL.VERTICES

    def conf(u, v):
        dx = abs(VERTICES[u][0] - VERTICES[v][0]); dx = min(dx, 7 - dx)
        dy = abs(VERTICES[u][1] - VERTICES[v][1]); dy = min(dy, 7 - dy)
        return max(dx, dy) <= 1

    def canon(row):
        items = sorted((int(c), int(v)) for c, v in row.items() if v != 0)
        if not items:
            return ()
        g = 0
        for _, v in items:
            g = math.gcd(g, abs(v))
        if g > 1:
            items = [(c, v // g) for c, v in items]
        if items[0][1] < 0:
            items = [(c, -v) for c, v in items]
        return tuple(items)

    def Xlin(b, c):
        return {offX + int(orbX[b, c]): 1}

    def Elin(b, c):
        return {int(v): coef for (v, coef) in E_param.get(int(orbTE[b, c]), [])}

    def Tlin(b, c):
        return {int(v): coef for (v, coef) in T_param.get(int(orbTE[b, c]), [])}

    def add_rows(dst, src, scale=1):
        for c, v in src.items():
            dst[c] = dst.get(c, 0) + scale * v

    # old 53 rows
    par = layout["par_old"]
    E_sum, _ = CL.OLD.build_sum_constraints(m, par)
    old_rows = []
    for r in E_sum:
        old_rows.append({j: int(round(float(v))) for j, v in enumerate(r) if abs(v) > 1e-12})
    for d in CL.OLD.CLOSED_ORBITS:
        old_rows.append({int(par["idx_b"][d]): 1})

    # zero rows
    xzero = [o for o, (sm, a, b) in enumerate(orb["orbX_key"]) if sm == 0 and b <= 1]
    xzero_cols = [offX + o for o in xzero]
    rep_s, rep_t = orb["rep_s"], orb["rep_t"]
    e_extra, e_extra_cols = [], set()
    t_extra, t_extra_cols = [], set()
    for o in range(orb["nte"]):
        s, t = int(rep_s[o]), int(rep_t[o])
        generic = (msg[s] != msg[t]) and conf(vert[s], vert[t])
        if generic and not bool(e_zero[o]):
            e_extra.append(o)
            for (v, coef) in E_param.get(o, []):
                e_extra_cols.add(int(v))
        if generic and not bool(t_zero[o]):
            t_extra.append(o)
            for (v, coef) in T_param.get(o, []):
                t_extra_cols.add(int(v))
    zero_rows = [{c: 1} for c in sorted(xzero_cols)] + [{c: 1} for c in sorted(e_extra_cols)] + [{c: 1} for c in sorted(t_extra_cols)]

    SX, SE, ST, ST2 = [], [], [], []

    def split_push(rows, seen, r):
        re = {c: int(round(v.real)) for c, v in r.items() if abs(v.real) > 1e-12}
        im = {c: int(round(v.imag)) for c, v in r.items() if abs(v.imag) > 1e-12}
        for part in (re, im):
            key = canon(part)
            if key and key not in seen:
                seen.add(key)
                rows.append({c: v for c, v in key})

    # SX
    seen = set()
    for b in range(M):
        r0 = {}
        for v in range(N):
            add_rows(r0, Xlin(b, 0 * N + v))
        for j in range(1, m):
            r = dict(r0)
            for v in range(N):
                add_rows(r, Xlin(b, j * N + v), -1)
            key = canon(r)
            if key and key not in seen:
                seen.add(key); SX.append({c: v for c, v in key})
    # SE
    seen = set()
    for b in range(M):
        r0 = {}
        for v in range(N):
            add_rows(r0, Elin(b, 0 * N + v))
        for j in range(1, m):
            r = dict(r0)
            for v in range(N):
                add_rows(r, Elin(b, j * N + v), -1)
            split_push(SE, seen, r)
    # ST
    seen = set()
    for b in range(M):
        r0 = {}
        for v in range(N):
            add_rows(r0, Tlin(b, 0 * N + v))
        for j in range(1, m):
            r = dict(r0)
            for v in range(N):
                add_rows(r, Tlin(b, j * N + v), -1)
            split_push(ST, seen, r)
    # ST2
    seen = set()
    for c in range(M):
        r0 = {}
        for u in range(N):
            add_rows(r0, Tlin(0 * N + u, c))
        for i in range(1, m):
            r = dict(r0)
            for u in range(N):
                add_rows(r, Tlin(i * N + u, c), -1)
            split_push(ST2, seen, r)

    return {
        "m": m, "orb": orb, "layout": layout, "n": n,
        "old_rows": old_rows, "zero_rows": zero_rows,
        "SX": SX, "SE": SE, "ST": ST, "ST2": ST2,
        "xzero_cols": xzero_cols, "e_extra_cols": sorted(e_extra_cols),
        "t_extra_cols": sorted(t_extra_cols),
        "xzero_orbit_ids": xzero,
    }


def sparse_from_rows(rows, n):
    from scipy import sparse
    ri, ci, va = [], [], []
    for i, r in enumerate(rows):
        for c, v in r.items():
            ri.append(i); ci.append(c); va.append(v)
    return sparse.csc_matrix((np.asarray(va, dtype=float), (np.asarray(ri, dtype=np.int32), np.asarray(ci, dtype=np.int32))), shape=(len(rows), n))
