#!/usr/bin/env python3
"""Search integer monomials in looped homomorphism densities q_T(G)=hom(T,G^circ)/n
for connected T with <=5 vertices, subject to gate targets and validity on all
unlabeled graphs up to 5 vertices.  Pure python + scipy.optimize.milp.
"""
from __future__ import annotations
import itertools, json, math
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = Path(__file__).resolve().parent

# ---------- bitmask graph utilities ----------
def cycle_masks(n):
    return tuple((1 << ((i - 1) % n)) | (1 << ((i + 1) % n)) for i in range(n))

def complement_masks(masks):
    n = len(masks)
    full = (1 << n) - 1
    return tuple((full ^ masks[i]) & ~(1 << i) for i in range(n))

def empty_masks(n):
    return tuple(0 for _ in range(n))

def strong_masks(A, B):
    n, m = len(A), len(B)
    out = []
    for i in range(n):
        for j in range(m):
            ra = A[i] | (1 << i)
            rb = B[j] | (1 << j)
            mask = 0
            for i2 in range(n):
                if (ra >> i2) & 1:
                    base = i2 * m
                    for j2 in range(m):
                        if (rb >> j2) & 1 and (i2 != i or j2 != j):
                            mask |= 1 << (base + j2)
            out.append(mask)
    return tuple(out)

def is_connected(masks):
    n = len(masks)
    if n == 0:
        return True
    seen = 1
    stack = [0]
    while stack:
        u = stack.pop()
        m = masks[u] & ~seen
        while m:
            b = m & -m
            v = b.bit_length() - 1
            seen |= b
            stack.append(v)
            m ^= b
    return seen == (1 << n) - 1

def canon(masks):
    n = len(masks)
    best = None
    for perm in itertools.permutations(range(n)):
        inv = [0] * n
        for i, p in enumerate(perm):
            inv[p] = i
        code = 0
        for a in range(n):
            for b in range(a + 1, n):
                if (masks[inv[a]] >> inv[b]) & 1:
                    code |= 1 << (a * n + b)
        if best is None or code < best:
            best = code
    return (n, best)

def all_unlabeled_up_to(N=5):
    out = {}
    for n in range(1, N + 1):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        seen = set()
        for bits in range(1 << len(pairs)):
            masks = [0] * n
            for k, (i, j) in enumerate(pairs):
                if (bits >> k) & 1:
                    masks[i] |= 1 << j
                    masks[j] |= 1 << i
            masks = tuple(masks)
            c = canon(masks)
            if c not in seen:
                seen.add(c)
                out[c] = masks
    return out

def alpha_exact(masks):
    n = len(masks)
    best = 0
    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if not cand:
            best = max(best, size)
            return
        b = cand & -cand
        v = b.bit_length() - 1
        rec(cand & ~masks[v] & ~b, size + 1)
        rec(cand ^ b, size)
    rec((1 << n) - 1, 0)
    return best

def hom_count(src_masks, tgt_masks, loops=False):
    k = len(src_masks)
    n = len(tgt_masks)
    allowed = tuple(tgt_masks[v] | (1 << v) for v in range(n)) if loops else tuple(tgt_masks)
    order = []
    placed = set()
    remaining = set(range(k))
    while remaining:
        def score(v):
            return sum(1 for u in placed if (src_masks[u] >> v) & 1)
        v = max(remaining, key=lambda x: (score(x), -x))
        order.append(v); placed.add(v); remaining.remove(v)
    pos = {v: i for i, v in enumerate(order)}
    pre = [[pos[u] for u in order[:i] if (src_masks[order[i]] >> u) & 1] for i in range(k)]
    assign = [-1] * k
    def rec(i):
        if i == k:
            return 1
        t = order[i]
        cand = (1 << n) - 1
        for j in pre[i]:
            cand &= allowed[assign[order[j]]]
        total = 0
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            assign[t] = v
            total += rec(i + 1)
            cand ^= b
        assign[t] = -1
        return total
    return rec(0)

if __name__ == "__main__":
    G = all_unlabeled_up_to(5)
    conn = {c: m for c, m in G.items() if is_connected(m) and c[0] >= 2}
    Ts = sorted(conn.keys(), key=lambda c: (c[0], c[1]))
    Tm = [conn[c] for c in Ts]
    print("test graphs:", len(G), "connected T:", len(Ts))
    C5, C7 = cycle_masks(5), cycle_masks(7)
    C7c = complement_masks(C7)
    gate = {"C5": C5, "C7": C7, "Cbar7": C7c}
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

    # q[T][graph] as Fraction
    import pickle
    cache = HERE / "q_cache.pkl"
    if cache.exists():
        with open(cache, "rb") as f:
            data = pickle.load(f)
        qvals, qgate = data["qvals"], data["qgate"]
    else:
        qvals = {}
        for gi, (gc, gm) in enumerate(G.items()):
            n = len(gm)
            qvals[gc] = [Fraction(hom_count(Tm[t], gm, loops=True), n) for t in range(len(Ts))]
        qgate = {}
        for gn, gm in gate.items():
            n = len(gm)
            qgate[gn] = [Fraction(hom_count(Tm[t], gm, loops=True), n) for t in range(len(Ts))]
        with open(cache, "wb") as f:
            pickle.dump({"qvals": qvals, "qgate": qgate}, f)

    # Build MILP: variables b_t integers in [-B,B]
    nT = len(Ts)
    rows = []
    lb = []
    ub = []
    def addrow(coeffs, lo, hi):
        rows.append(coeffs); lb.append(lo); ub.append(hi)
    # validity on all graphs <=5: sum b ln q >= ln(alpha/n)
    for gc, gm in G.items():
        n = len(gm)
        a = alpha_exact(gm)
        row = np.array([math.log(float(qvals[gc][t])) for t in range(nT)])
        addrow(row, math.log(a / n) if a > 0 else -1e9, np.inf)
    # C5 gate2
    addrow(np.array([math.log(float(qgate["C5"][t])) for t in range(nT)]), math.log(math.sqrt(5) / 5), np.inf)
    # C7 window [sqrt10, theta)
    r7 = np.array([math.log(float(qgate["C7"][t])) for t in range(nT)])
    addrow(r7, math.log(math.sqrt(10) / 7), math.log(theta / 7) - 1e-10)
    # Cbar7 gate3 > 1/theta
    rb = np.array([math.log(float(qgate["Cbar7"][t])) for t in range(nT)])
    addrow(rb, math.log(1 / theta) + 1e-10, np.inf)
    # product >=7
    addrow(r7 + rb, -math.log(7), np.inf)
    A = np.array(rows)
    lb = np.array(lb); ub = np.array(ub)
    print("constraints:", A.shape, "finite log entries check",
          np.all(np.isfinite(A)))
    # search with bounds and objective minimize L1 via split vars? try plain feasibility several bounds
    for B in (1, 2, 3, 5):
        res = milp(c=np.zeros(nT), integrality=np.ones(nT), bounds=Bounds(-B, B),
                   constraints=LinearConstraint(A, lb, ub), options={"time_limit": 30})
        print("B=", B, "status", res.status, res.message)
        if res.x is not None:
            b = np.round(res.x).astype(int)
            nz = [(Ts[t], int(b[t])) for t in range(nT) if b[t] != 0]
            print("nz:", nz)
            # exact values
            def phi(gm_q, n):
                val = Fraction(n)
                for t in range(nT):
                    val *= gm_q[t] ** int(b[t])
                return val
            for gn in ["C5", "C7", "Cbar7"]:
                print(gn, float(phi(qgate[gn], len(gate[gn]))))
            # minimal validity margins
            worst = []
            for gc, gm in G.items():
                val = phi(qvals[gc], len(gm))
                aa = alpha_exact(gm)
                worst.append((float(val) - aa, gc, aa, float(val)))
            worst.sort()
            print("worst validity margins:", worst[:6])
            break
