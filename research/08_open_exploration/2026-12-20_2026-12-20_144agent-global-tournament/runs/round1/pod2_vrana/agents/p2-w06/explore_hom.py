#!/usr/bin/env python3
"""Exploration: exact looped/ordinary homomorphism counts on base gate graphs
and search over monomial multiplicative invariants built from connected T <= 5.
Completely self-contained (pure Python + numpy optional).
"""
from __future__ import annotations
import itertools, json, math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent

# ---------- graph utilities (adjacency as tuple of int bitmasks) ----------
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
    fullB = (1 << m) - 1
    fullA = (1 << n) - 1
    out = []
    for i in range(n):
        for j in range(m):
            # neighbors in strong: (i'~i or i'=i) and (j'~j or j'=j), excluding self
            ra = A[i] | (1 << i)
            rb = B[j] | (1 << j)
            mask = 0
            for i2 in range(n):
                if (ra >> i2) & 1:
                    for j2 in range(m):
                        if (rb >> j2) & 1:
                            v = i2 * m + j2
                            if v != i * m + j:
                                mask |= 1 << v
            out.append(mask)
    return tuple(out)

def masks_of_adjmat(A):
    n = len(A)
    return tuple(sum((1 << j) for j in range(n) if A[i][j]) for i in range(n))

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

def components(masks):
    n = len(masks)
    seen = 0
    comps = []
    for s in range(n):
        if (seen >> s) & 1:
            continue
        comp = [s]
        seen |= 1 << s
        stack = [s]
        while stack:
            u = stack.pop()
            m = masks[u] & ~seen
            while m:
                b = m & -m
                v = b.bit_length() - 1
                seen |= b
                comp.append(v)
                stack.append(v)
                m ^= b
        comps.append(comp)
    return comps

# ---------- unlabeled graph enumeration up to 5 vertices ----------
def canon(masks):
    n = len(masks)
    best = None
    for perm in itertools.permutations(range(n)):
        # relabel old vertex i -> new perm[i]
        inv = [0] * n
        for i, p in enumerate(perm):
            inv[p] = i
        code = 0
        for a in range(n):
            for b in range(a + 1, n):
                old_a, old_b = inv[a], inv[b]
                if (masks[old_a] >> old_b) & 1:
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

# ---------- exact hom counting ----------
def hom_count(src_masks, tgt_masks, loops=False):
    """Number of homomorphisms src -> tgt.
    tgt_masks: bitmask adjacency (no loops).
    loops=True: target has a loop at every vertex (strong-product factor N = I+A)."""
    k = len(src_masks)
    n = len(tgt_masks)
    if loops:
        allowed = tuple(tgt_masks[v] | (1 << v) for v in range(n))
    else:
        allowed = tuple(tgt_masks)
    # choose source vertex order: greedy max connections to already placed
    order = []
    placed = set()
    remaining = set(range(k))
    while remaining:
        def score(v):
            return sum(1 for u in placed if (src_masks[u] >> v) & 1)
        v = max(remaining, key=lambda x: (score(x), -x))
        order.append(v)
        placed.add(v)
        remaining.remove(v)
    pre = [[] for _ in order]
    pos = {v: i for i, v in enumerate(order)}
    for i, v in enumerate(order):
        for u in order[:i]:
            if (src_masks[v] >> u) & 1:
                pre[i].append(pos[u])
    assign = [-1] * k

    def rec(i):
        if i == k:
            return 1
        t = order[i]
        cand = (1 << n) - 1
        for j in pre[i]:
            u = order[j]
            cand &= allowed[assign[u]]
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

def hom_count_small_src(src_masks, tgt_masks):
    return hom_count(src_masks, tgt_masks, loops=False)

# ---------- gate graphs ----------
C5 = cycle_masks(5)
C7 = cycle_masks(7)
C7c = complement_masks(C7)
graphs = {
    "Kbar_2": empty_masks(2),
    "Kbar_3": empty_masks(3),
    "Kbar_4": empty_masks(4),
    "C5": C5,
    "C7": C7,
    "Cbar7": C7c,
    "C5_sq": strong_masks(C5, C5),
    "C7_sq": strong_masks(C7, C7),
    "C7_x_Cbar7": strong_masks(C7, C7c),
}

if __name__ == "__main__":
    G = all_unlabeled_up_to(5)
    conn = {c: m for c, m in G.items() if is_connected(m)}
    print("total graphs <=5:", len(G), "connected:", len(conn))
    # base values of q_T(G) = hom(T, G^circ)/n
    base_names = ["C5", "C7", "Cbar7"]
    q = {}
    for c, m in sorted(conn.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        row = {}
        for gname in base_names:
            gm = graphs[gname]
            h = hom_count(m, gm, loops=True)
            row[gname] = Fraction(h, len(gm))
        q[c] = row
    # print distribution for T with up to 4 vertices, and selected 5-vertex
    print("\nT (n,code) | q(C5) q(C7) q(Cbar7)")
    for c, row in q.items():
        if c[0] <= 4 or c[0] == 5:
            print(c, "|", float(row["C5"]), float(row["C7"]), float(row["Cbar7"]))
    # save exact data
    dat = {f"{c[0]}_{c[1]}": {k: str(v) for k, v in row.items()} for c, row in q.items()}
    (HERE / "qT_base.json").write_text(json.dumps(dat, indent=1))
    print("\nwrote qT_base.json")
