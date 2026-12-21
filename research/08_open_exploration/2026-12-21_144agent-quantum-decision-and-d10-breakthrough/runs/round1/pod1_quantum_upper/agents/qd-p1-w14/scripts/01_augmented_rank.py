#!/usr/bin/env python3
"""Exact structural analysis of the m=11 degree-4 K-lift:
   - base 53 equalities (rank 27)
   - 552 missing exact zero orbits (3 X + 177 E + 372 T)
   - sum-rule identities from sum_u A_i^u = H (message-sum independence)
computes ranks modularly and reports the nullspace dimension.
Writes outputs/augmented_rank.json.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
AG = HERE.parent
OUT = AG / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import clique_localizers as CL

m = 11
N = 49
orb = CL.build_orbits(m)
layout = CL.build_layout(m, orb)
n = layout["npar"]
nold = layout["nold"]
offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]
nX, nE, nT = layout["nX"], layout["nE_real"], layout["nT_real"]
msg = orb["msg"]; vert = orb["vert"]
orbX = orb["orbX"]; orbTE = orb["orbTE"]
E_param = layout["E_param"]; T_param = layout["T_param"]
t_zero = orb["t_zero"]; e_zero = orb["e_zero"]
M = orb["M"]
VERTICES = CL.VERTICES

def conf(u, v):
    dx = abs(VERTICES[u][0] - VERTICES[v][0]); dx = min(dx, 7 - dx)
    dy = abs(VERTICES[u][1] - VERTICES[v][1]); dy = min(dy, 7 - dy)
    return max(dx, dy) <= 1

def canon(row):
    """canonical tuple for a sparse rational/integer row (dict col->number) ignoring zeros."""
    items = sorted((int(c), int(v)) for c, v in row.items() if v != 0)
    if not items:
        return ()
    g = 0
    import math
    for _, v in items:
        g = math.gcd(g, abs(v))
    if g > 1:
        items = [(c, v // g) for c, v in items]
    c0, v0 = items[0]
    if v0 < 0:
        items = [(c, -v) for c, v in items]
    return tuple(items)

# ---- moment linear functionals in the 4957 parameters (exact integer/complex) ----
def Xlin(b, c):
    return {offX + int(orbX[b, c]): 1}

def Elin(b, c):
    o = int(orbTE[b, c])
    return {int(v): coef for (v, coef) in E_param.get(o, [])}

def Tlin(b, c):
    o = int(orbTE[b, c])
    return {int(v): coef for (v, coef) in T_param.get(o, [])}

def add_rows(dst, src, scale=1):
    for c, v in src.items():
        dst[c] = dst.get(c, 0) + scale * v

# ---- family: old 53 equality rows ----
t0 = time.time()
par = layout["par_old"]
E_sum, rank_sum = CL.OLD.build_sum_constraints(m, par)
E_sum = [list(map(int, r)) for r in E_sum]
old_rows = []
for r in E_sum:
    old_rows.append({j: v for j, v in enumerate(r) if v != 0})
closed_rows = []
for d in CL.OLD.CLOSED_ORBITS:
    closed_rows.append({int(par["idx_b"][d]): 1})
old_rows += closed_rows
print("old rows", len(old_rows))

# ---- family: missing zero orbits ----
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
print(f"zero rows: X {len(xzero_cols)} E {len(e_extra_cols)} T {len(t_extra_cols)} total {len(zero_rows)}")

# ---- family: sum rules ----
SX, SE, ST, ST2 = [], [], [], []
def push_unique(seen, rows, row):
    # row: dict col-> int (or complex)
    for part in (row,):
        key = canon(part)
        if key and key not in seen:
            seen.add(key); rows.append({c: v for c, v in key})
# SX: for each b, j=1..m-1: sum_v X(b,(j,v)) - sum_v X(b,(0,v)) = 0
seen = set()
for b in range(M):
    r0 = {}
    for v in range(N):
        add_rows(r0, Xlin(b, 0 * N + v))
    for j in range(1, m):
        r = dict(r0)
        for v in range(N):
            add_rows(r, Xlin(b, j * N + v), -1)
        push_unique(seen, SX, r)
print("SX rows", len(SX))

# SE: complex sum rules -> real/imag rows
seen = set()
for b in range(M):
    r0 = {}
    for v in range(N):
        add_rows(r0, Elin(b, 0 * N + v))
    for j in range(1, m):
        r = dict(r0)
        for v in range(N):
            add_rows(r, Elin(b, j * N + v), -1)
        re = {c: int(round(v.real)) for c, v in r.items() if abs(v.real) > 1e-12}
        im = {c: int(round(v.imag)) for c, v in r.items() if abs(v.imag) > 1e-12}
        for part in (re, im):
            key = canon(part)
            if key and key not in seen:
                seen.add(key); SE.append({c: v for c, v in key})
print("SE rows", len(SE))

# ST: second index sum over messages j: sum_v T(b,(j,v)) independent of j
seen = set()
for b in range(M):
    r0 = {}
    for v in range(N):
        add_rows(r0, Tlin(b, 0 * N + v))
    for j in range(1, m):
        r = dict(r0)
        for v in range(N):
            add_rows(r, Tlin(b, j * N + v), -1)
        re = {c: int(round(v.real)) for c, v in r.items() if abs(v.real) > 1e-12}
        im = {c: int(round(v.imag)) for c, v in r.items() if abs(v.imag) > 1e-12}
        for part in (re, im):
            key = canon(part)
            if key and key not in seen:
                seen.add(key); ST.append({c: v for c, v in key})
print("ST rows", len(ST))

# ST2: sum over first index message i: sum_u T((i,u),c) independent of i
seen = set()
for c in range(M):
    r0 = {}
    for u in range(N):
        add_rows(r0, Tlin(0 * N + u, c))
    for i in range(1, m):
        r = dict(r0)
        for u in range(N):
            add_rows(r, Tlin(i * N + u, c), -1)
        re = {c2: int(round(v.real)) for c2, v in r.items() if abs(v.real) > 1e-12}
        im = {c2: int(round(v.imag)) for c2, v in r.items() if abs(v.imag) > 1e-12}
        for part in (re, im):
            key = canon(part)
            if key and key not in seen:
                seen.add(key); ST2.append({c: v for c, v in key})
print("ST2 rows", len(ST2))

# ---- modular rank over GF(p) of sparse integer rows ----
def gf_rank(rows, p):
    basis = {}  # pivot col -> dict row reduced
    rank = 0
    for row in rows:
        r = {c: (v % p) for c, v in row.items() if v % p}
        while r:
            c = min(r)
            a = r[c]
            if c in basis:
                br = basis[c]
                inv = pow(a, p - 2, p)
                # eliminate: r -= a*inv*br? basis pivot normalized to 1
                for cc, vv in br.items():
                    nv = (r.get(cc, 0) - a * vv) % p
                    if nv:
                        r[cc] = nv
                    elif cc in r:
                        del r[cc]
            else:
                inv = pow(a, p - 2, p)
                basis[c] = {cc: (vv * inv) % p for cc, vv in r.items()}
                rank += 1
                break
    return rank

p = 1000003
t0 = time.time()
r_old = gf_rank(old_rows, p); print("rank old:", r_old, "time", round(time.time()-t0, 1))
t0 = time.time()
r_oz = gf_rank(old_rows + zero_rows, p); print("rank old+zeros:", r_oz, "+", r_oz - r_old, "time", round(time.time()-t0, 1))
t0 = time.time()
r_ozx = gf_rank(old_rows + zero_rows + SX, p); print("rank +SX:", r_ozx, "+", r_ozx - r_oz, "time", round(time.time()-t0, 1))
t0 = time.time()
r_ozxe = gf_rank(old_rows + zero_rows + SX + SE, p); print("rank +SE:", r_ozxe, "+", r_ozxe - r_ozx, "time", round(time.time()-t0, 1))
t0 = time.time()
r_ozxet = gf_rank(old_rows + zero_rows + SX + SE + ST, p); print("rank +ST:", r_ozxet, "+", r_ozxet - r_ozxe, "time", round(time.time()-t0, 1))
t0 = time.time()
r_all = gf_rank(old_rows + zero_rows + SX + SE + ST + ST2, p); print("rank +ST2:", r_all, "+", r_all - r_ozxet, "time", round(time.time()-t0, 1))

# second prime consistency
p2 = 998244353
r_all2 = gf_rank(old_rows + zero_rows + SX + SE + ST + ST2, p2)
print("rank mod p2:", r_all2)

out = {
    "agent": "qd-p1-w14", "task": "exact augmented equalities / nullspace parameterization",
    "m": m, "n_total": n, "nold": nold, "offsets": {"X": offX, "E": offE, "T": offT},
    "counts": {
        "old_rows": len(old_rows), "old_rank_mod_p": r_old,
        "zero_rows": {"X": len(xzero_cols), "E": len(e_extra_cols), "T": len(t_extra_cols), "total": len(zero_rows)},
        "sum_rule_rows": {"SX": len(SX), "SE": len(SE), "ST": len(ST), "ST2": len(ST2)},
    },
    "ranks_mod_p": {"p": p, "old": r_old, "old+zeros": r_oz, "old+zeros+SX": r_ozx,
                    "old+zeros+SX+SE": r_ozxe, "old+zeros+SX+SE+ST": r_ozxet,
                    "all": r_all, "all_mod_p2": r_all2},
    "nullspace_dims": {"base_53": n - r_old, "after_zeros": n - r_oz,
                        "after_SX": n - r_ozx, "after_SE": n - r_ozxe,
                        "after_ST": n - r_ozxet, "after_all": n - r_all},
    "x_zero_orbit_ids": xzero, "x_zero_cols": xzero_cols,
    "n_e_extra_orbits": len(e_extra), "n_t_extra_orbits": len(t_extra),
}
(OUT / "augmented_rank.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out["nullspace_dims"], indent=1))
