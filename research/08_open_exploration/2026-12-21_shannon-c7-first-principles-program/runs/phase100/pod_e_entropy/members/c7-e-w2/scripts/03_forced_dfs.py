#!/usr/bin/env python3
"""p100-w2: independent forced-zero branch-and-bound certificate for
  P_B(a.y != 0) >= c12   for every nonzero functional a on W=span(D_B),
for B=n21,n24new,n30new.

Method: collapse +-pairs y,-y to one representative with pair mass q(y)=2u^{wt(y)}/Z.
Along a search node: F = set of pairs already forced zero (span basis), M = mass of
pairs already chosen nonzero.  Seeking a functional with total outside mass < c12,
any undecided pair with q(y) >= c12-M must be zero (otherwise mass >= c12).  Force
all such pairs into F.  If dim span(F)=dim W then only the zero functional vanishes
on F -> node closes.  Else branch on next pair: zero (add to F) or nonzero (M+=q).
"""
from __future__ import annotations
import json, math, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
P = 7
INV7 = [0, 1, 4, 5, 2, 3, 6]

# 130-digit pi for Decimal cos(pi/7)
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193852110555964462294895493038196")

def decimal_cos(x, terms=90):
    xx = x * x
    term = Decimal(1); s = Decimal(1)
    for k in range(1, terms):
        term = -term * xx / Decimal((2*k-1)*(2*k))
        s += term
    return s

def decimal_u(prec=110):
    getcontext().prec = prec
    c = decimal_cos(PI / Decimal(7))
    return Decimal(1) / (Decimal(2) * c)

def rank_piv(M):
    A = np.array(M, dtype=np.int64) % 7
    r = 0; piv = []
    for c in range(A.shape[1]):
        idx = np.flatnonzero(A[r:, c])
        if len(idx) == 0:
            continue
        pr = r + int(idx[0]); A[[r, pr]] = A[[pr, r]]
        A[r] = A[r] * INV7[int(A[r, c])] % 7
        rows = np.flatnonzero(A[r+1:, c]) + r + 1
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[r][None, :]) % 7
        piv.append(int(c)); r += 1
        if r == A.shape[0]:
            break
    return r, piv

class Basis:
    def __init__(self):
        self.basis = {}
        self.rank = 0
    def copy(self):
        b = Basis.__new__(Basis); b.basis = {k: v.copy() for k, v in self.basis.items()}; b.rank = self.rank; return b
    def insert(self, v):
        v = np.array(v, dtype=np.int64) % 7
        for p in sorted(self.basis):
            if v[p] % 7:
                v = (v - int(v[p]) * self.basis[p]) % 7
        nz = np.nonzero(v)[0]
        if len(nz) == 0:
            return False
        p = int(nz[0]); v = (v * INV7[int(v[p])]) % 7
        for q in list(self.basis):
            if self.basis[q][p] % 7:
                self.basis[q] = (self.basis[q] - int(self.basis[q][p]) * v) % 7
        self.basis[p] = v; self.rank += 1
        return True

def build_pairs(name, z):
    """z: (N,d) int8 projected rows spanning W.  Return canonical +- reps, weights."""
    D = z.astype(np.int64) % 7
    # first nonzero coordinate, take the representative whose value is in {1,2,3}
    nz = D != 0
    has = nz.any(axis=1)
    first = np.argmax(nz, axis=1)
    val = D[np.arange(len(D)), first]
    keep = has & (val <= 3)
    reps = D[keep].astype(np.int16)
    return reps

def run(name, cD, node_cap=5_000_000):
    t0 = time.time()
    f = np.load(OUT / f"D_{name}.npz")
    Dfull = f["D"]; wt = f["wt"]; K = f["K"]
    rW, piv = rank_piv(Dfull)
    z = Dfull[:, piv].astype(np.int16)
    reps = build_pairs(name, z)
    # weights of reps: match by recompute from full row? store full filtered weights before projection
    Dm = Dfull.astype(np.int64) % 7
    nz = Dm != 0; first = np.argmax(nz, axis=1); val = Dm[np.arange(len(Dm)), first]
    keep = nz.any(axis=1) & (val <= 3)
    wr = wt[keep]
    order = np.argsort(wr, kind="stable")
    reps = reps[order]; wr = wr[order]
    # sanity: each rep pair count
    N = len(Dfull)
    assert len(reps) == (N - 1) // 2, (len(reps), N)
    # Decimal constants
    uD = decimal_u(105)
    # exact weight counts of full D: Z = sum cnt*w
    vals, cnts = np.unique(wt, return_counts=True)
    Z = sum(Decimal(int(cc)) * (uD ** int(ww)) for ww, cc in zip(vals, cnts))
    uniq = sorted(set(wr.tolist()))
    cntW = {int(w): int((wr == w).sum()) for w in uniq}
    qcache = {int(w): (Decimal(2) * (uD ** int(w))) / Z for w in uniq}
    # prefix index for each weight w (all pairs of weight <=w appear before it)
    prefix = {}
    acc = 0
    for w in uniq:
        acc += cntW[w]; prefix[w] = acc
    qdesc = [qcache[w] for w in uniq]  # descending
    stats = {"nodes": 0, "max_depth": 0, "closed_rank": 0, "closed_end": 0, "pruned": 0}
    sys.setrecursionlimit(100000)
    def Nlim(b):
        # number of pairs from start with q>=b; uniq ordered ascending weight(desc q)
        for i, w in enumerate(uniq):
            if qcache[w] < b:
                return prefix[uniq[i-1]] if i > 0 else 0
        return prefix[uniq[-1]]
    def dfs(p, basis, M, depth):
        stats["nodes"] += 1
        if stats["nodes"] > node_cap:
            raise RuntimeError("node cap %d" % node_cap)
        if depth > stats["max_depth"]: stats["max_depth"] = depth
        while True:
            b = cD - M
            if b <= 0:
                stats["pruned"] += 1; return
            nl = Nlim(b)
            if nl <= p: break
            for i in range(p, nl):
                basis.insert(reps[i].astype(np.int64))
            p = nl
        if basis.rank == rW:
            stats["closed_rank"] += 1; return
        b = cD - M
        if p >= len(reps):
            stats["closed_end"] += 1; return
        # branch zero
        bz = basis.copy(); bz.insert(reps[p].astype(np.int64))
        dfs(p + 1, bz, M, depth + 1)
        # branch nonzero
        q = qcache[int(wr[p])]
        M2 = M + q
        if M2 < cD:
            dfs(p + 1, basis.copy(), M2, depth + 1)
        else:
            stats["pruned"] += 1
    dfs(0, Basis(), Decimal(0), 0)
    res = dict(name=name, d=int(rW), Npairs=int(len(reps)), c=str(cD),
               proved=bool(stats["closed_rank"] > 0 and stats["closed_end"] == 0),
               nodes=stats["nodes"], max_depth=stats["max_depth"],
               closed_rank=stats["closed_rank"], closed_end=stats["closed_end"],
               pruned=stats["pruned"], elapsed=round(time.time() - t0, 3),
               Decimal=dict(u=str(uD), Z=str(Z)))
    return res

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "n21"
    cap = int(sys.argv[2]) if len(sys.argv) > 2 else 5_000_000
    getcontext().prec = 110
    d21 = Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
    l21 = Decimal("0.05588606702367638")
    d12 = Decimal("0.0035518952554371985"); l12 = Decimal("0.04854721834766851")
    c21 = d21 / (d21 + l21); c12 = d12 / (d12 + l12)
    mapping = {"n21": c12, "n24new": c12, "n30new": c12}
    cD = mapping[mode]
    print("running", mode, "c12=", str(cD)[:30], flush=True)
    r = run(mode, cD, node_cap=cap)
    print(json.dumps(r, indent=1))
    (OUT / f"03_dfs_{mode}_c12.json").write_text(json.dumps(r, indent=1))
