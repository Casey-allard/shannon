#!/usr/bin/env python3
"""Prototype: independent character-theoretic block counts for degree-4 reductions."""
from __future__ import annotations
import itertools, json, math
from collections import Counter
import numpy as np

N = 7
VERTS = [(x, y) for x in range(N) for y in range(N)]
VIDX = {v: i for i, v in enumerate(VERTS)}

# ---------------- D14 ----------------
D14 = [(k, j) for k in range(7) for j in (0, 1)]
def d14_mul(a, b):
    k, j = a; l, m = b
    return ((k + ((-1) ** j) * l) % 7, (j + m) % 2)
def d14_inv(a):
    k, j = a
    return ((-1) ** j * (7 - k) % 7, j) if False else (( (-1) ** j * (-k) ) % 7, j)
def d14_act(g, x):
    k, j = g
    return (k + x) % 7 if j == 0 else (k - x) % 7
def d14_fix(g):
    k, j = g
    if j == 0:
        return 7 if k == 0 else 0
    return 1  # x = k-x => 2x=k unique mod 7
def d14_char(name, g):
    k, j = g
    if name == "A1": return 1.0
    if name == "A2": return (-1.0) ** j
    m = int(name[1])
    return 2.0 * math.cos(2 * math.pi * m * k / 7) if j == 0 else 0.0
def d14_mat(name, g):
    k, j = g
    if name == "A1": return np.array([[1.0]])
    if name == "A2": return np.array([[(-1.0) ** j]])
    m = int(name[1]); th = 2 * math.pi * m * k / 7
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    if j == 0: return R
    return R @ np.array([[1.0, 0.0], [0.0, -1.0]])
D14_NAMES = ["A1", "A2", "E1", "E2", "E3"]
D14_DIM = {"A1": 1, "A2": 1, "E1": 2, "E2": 2, "E3": 2}

# ---------------- Aut = (D14 x D14) : S2 ----------------
AUT = [(g1, g2, sw) for g1 in D14 for g2 in D14 for sw in (0, 1)]
assert len(AUT) == 392
def aut_apply(el, v):
    g1, g2, sw = el; x, y = v
    if sw == 0: return (d14_act(g1, x), d14_act(g2, y))
    return (d14_act(g1, y), d14_act(g2, x))
def aut_fix(el):
    g1, g2, sw = el
    if sw == 0: return d14_fix(g1) * d14_fix(g2)
    # x = g1(y), y = g2(x) -> y = g2(g1(y)) = (g2*g1)(y)
    return d14_fix(d14_mul(g2, g1))

# irreps of Aut
AUT_IRREPS = []  # (name, dim, charfn)
for rho in D14_NAMES:
    for sign in (1, -1):
        dim = D14_DIM[rho] ** 2
        def make_char(rho=rho, sign=sign):
            def ch(el):
                g1, g2, sw = el
                if sw == 0:
                    return d14_char(rho, g1) * d14_char(rho, g2)
                return sign * float(np.trace(d14_mat(rho, g1) @ d14_mat(rho, g2)))
            return ch
        AUT_IRREPS.append((f"{rho}_{'p' if sign>0 else 'm'}", dim, make_char()))
for rho, sig in itertools.combinations(D14_NAMES, 2):
    dim = 2 * D14_DIM[rho] * D14_DIM[sig]
    def make_char(rho=rho, sig=sig):
        def ch(el):
            g1, g2, sw = el
            if sw == 1: return 0.0
            return d14_char(rho, g1) * d14_char(sig, g2) + d14_char(sig, g1) * d14_char(rho, g2)
        return ch
    AUT_IRREPS.append((f"{rho}x{sig}", dim, make_char()))
assert sum(d * d for _, d, _ in AUT_IRREPS) == 392

# character orthogonality self-test
for i, (ni, di, ci) in enumerate(AUT_IRREPS):
    s = sum(ci(g) for g in AUT) / 392.0
    assert abs(s - (1.0 if ni == "A1_p" else 0.0)) < 1e-8, (ni, s)

FIX = np.array([aut_fix(g) for g in AUT], dtype=float)
CHARS = np.array([[ch(g) for g in AUT] for _, _, ch in AUT_IRREPS])
MULT_V = CHARS @ FIX / 392.0
MULT_VV = CHARS @ (FIX ** 2) / 392.0
print("Aut P_V multiplicities:", {AUT_IRREPS[i][0]: round(float(MULT_V[i]), 6) for i in range(len(AUT_IRREPS)) if abs(MULT_V[i]) > 1e-8})
print("Aut P_VxP_V multiplicities:", {AUT_IRREPS[i][0]: round(float(MULT_VV[i]), 6) for i in range(len(AUT_IRREPS)) if abs(MULT_VV[i]) > 1e-8})
print("sum dim*mV", sum(d * m for (_, d, _), m in zip(AUT_IRREPS, MULT_V)))
print("sum dim*mVV", sum(d * m for (_, d, _), m in zip(AUT_IRREPS, MULT_VV)))

# ---------------- S_m irreps/message multiplicities ----------------
def sm_data(m):
    """Return list of (name, dim, mult_len1, mult_len2) for S_m irreps."""
    if m == 2:
        return [("triv", 1, 1, 2), ("sign", 1, 1, 2)]
    if m == 3:
        return [("triv", 1, 1, 2), ("std", 2, 1, 3), ("sign", 1, 0, 1)]
    assert m >= 4
    return [
        ("triv", 1, 1, 2),
        ("std", m - 1, 1, 3),
        ("(m-2,2)", m * (m - 3) // 2, 0, 1),
        ("(m-2,1,1)", (m - 1) * (m - 2) // 2, 0, 1),
    ]

def m2_block_sizes(m):
    out = []
    tot = 0
    for lam, dl, ml1, ml2 in sm_data(m):
        for j, (mu, dmu, _) in enumerate(AUT_IRREPS):
            s = (1 if (lam == "triv" and mu == "A1_p") else 0)
            s += ml1 * int(round(float(MULT_V[j])))
            s += ml2 * int(round(float(MULT_VV[j])))
            if s > 0:
                out.append({"lambda": lam, "mu": mu, "block": int(s), "dim_lambda": dl, "dim_mu": dmu})
                tot += dl * dmu * s
    return out, tot

if __name__ == "__main__":
    for m in (2, 3, 10, 11):
        blocks, tot = m2_block_sizes(m)
        print(f"\nM_2 m={m}: nblocks={len(blocks)} total={tot} expected={1 + m*49 + m*m*2401} maxblock={max(b['block'] for b in blocks)}")
        # per lambda summary
        for lam in sorted({b['lambda'] for b in blocks}):
            bs = [b['block'] for b in blocks if b['lambda'] == lam]
            print(f"   lambda={lam}: nblocks={len(bs)} max={max(bs)} sum={sum(bs)} sizes={bs}")


# =====================  Subgroup D4 decompositions ===========================
IDENT = tuple(range(49))

def perm_of(el):
    return tuple(VIDX[aut_apply(el, v)] for v in VERTS)

ALL_PERMS = {perm_of(a): a for a in AUT}

def comp(p, q):
    """p after q on vertices."""
    return tuple(p[q[i]] for i in range(49))

def perm_order(p):
    cur = IDENT; n = 0
    while True:
        cur = tuple(p[cur[i]] for i in range(49)); n += 1
        if cur == IDENT: return n
        if n > 12: raise RuntimeError

def subgroup_closure(gens):
    S = set(gens); S.add(IDENT)
    changed = True
    while changed:
        changed = False
        cur = list(S)
        for a in cur:
            for b in cur:
                c = comp(a, b)
                if c not in S:
                    S.add(c); changed = True
    return S

def d4_decomp(S, label):
    assert len(S) == 8, (label, len(S))
    byord = {1: [], 2: [], 4: []}
    for p in S:
        byord[perm_order(p)].append(p)
    assert (len(byord[1]), len(byord[2]), len(byord[4])) == (1, 5, 2), (label, {o: len(v) for o, v in byord.items()})
    ident = byord[1][0]
    r = byord[4][0]
    r2 = comp(r, r)
    r3 = comp(r, r2)
    s = None
    for cand in byord[2]:
        if comp(cand, comp(r, cand)) == r3:
            s = cand; break
    assert s is not None, label
    # elements r^k and r^k s  (use r^k then s composed on left: s o r^k)
    els = {}
    for k in range(4):
        rk = ident
        for _ in range(k): rk = comp(r, rk)
        els[(k, 0)] = rk
        els[(k, 1)] = comp(s, rk)
    assert set(els.values()) == S
    def chi(name, elem):
        k, j = elem
        if name == "A1": return 1
        if name == "A2": return 1 if j == 0 else -1
        if name == "B1": return (-1) ** k
        if name == "B2": return (-1) ** (k + j)
        if name == "E":
            if k == 0 and j == 0: return 2
            if k == 2 and j == 0: return -2
            return 0
        raise ValueError(name)
    fix = {e: sum(1 for i in range(49) if g[i] == i) for e, g in els.items()}
    mults = {}
    for name in ("A1", "A2", "B1", "B2", "E"):
        m = sum(chi(name, e) * fix[e] for e in els) / 8.0
        assert abs(m - round(m)) < 1e-8
        mults[name] = int(round(m))
    dims = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}
    assert sum(dims[n] * mults[n] for n in dims) == 49, (label, mults)
    return mults

D4_V0 = [a for a in AUT if aut_apply(a, (0, 0)) == (0, 0)]
mults_v0 = d4_decomp(subgroup_closure([perm_of(a) for a in D4_V0]), "D4(vertex0)")
print("\nD4(vertex0) multiplicities:", mults_v0)

Q0 = [(0, 0), (0, 1), (1, 0), (1, 1)]
def imgset(a): return {aut_apply(a, v) for v in Q0}
STAB_Q0 = [a for a in AUT if imgset(a) == set(Q0)]
print("stab Q0 order", len(STAB_Q0))
mults_q0 = d4_decomp(subgroup_closure([perm_of(a) for a in STAB_Q0]), "D4(Q0)")
print("D4(Q0) multiplicities:", mults_q0)

def localizer_blocks(m, mults):
    out = []
    for lam in ("triv", "std"):
        for nu in ("A1", "A2", "B1", "B2", "E"):
            d = mults[nu]; dimnu = 2 if nu == "E" else 1
            if lam == "triv": s = 2 * d + (1 if nu == "A1" else 0)
            else:
                if m < 3: continue
                s = d
            if s > 0:
                out.append({"sector": lam, "D4": nu, "block": int(s), "dim_D4": dimnu})
    return out

print("\nsite localizer blocks on W (S_{m-1} x D4(vertex0)):")
for m in (2, 3, 10, 11):
    b = localizer_blocks(m, mults_v0)
    print(" m=", m, "sizes", [x["block"] for x in b], "sum", sum(x["block"] for x in b))
print("\nclique localizer blocks on W (S_{m-1} x D4(Q0)):")
for m in (2, 3, 10, 11):
    b = localizer_blocks(m, mults_q0)
    print(" m=", m, "sizes", [x["block"] for x in b], "sum", sum(x["block"] for x in b))
