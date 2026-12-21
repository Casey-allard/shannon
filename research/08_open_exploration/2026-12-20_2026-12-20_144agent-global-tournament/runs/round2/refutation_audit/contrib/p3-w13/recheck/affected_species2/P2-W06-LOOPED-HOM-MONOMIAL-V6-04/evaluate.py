#!/usr/bin/env python3
"""P2-W06-LOOPED-HOM-MONOMIAL-V6-04 (Species 2 evaluator, gate v5).

phi(G) = n(G) * prod_{T in Conn(<=5)} q_T(G)^{b_T},
q_T(G) = hom(T, G^circ) / n(G),  G^circ = G with a loop at every vertex.

The graph T runs over the 30 connected unlabeled graphs on 2..5 vertices, keyed
by (n, canonical_code).  All looped homomorphism counts and values are exact
rationals; only the final JSON rendering converts to float.  Strong-product
multiplicativity is exact: N_{G x H} = N_G (Kronecker) N_H implies
hom(T,(G x H)^circ)=hom(T,G^circ) hom(T,H^circ), hence q_T is multiplicative and
phi is exactly strong-product multiplicative (so C5_sq, C7_sq, C7_x_Cbar7 values
are exact squares/products of base values).
"""
from __future__ import annotations
import itertools, json, math
from fractions import Fraction

# exponent vector found by integer LP (all 14 v6 gate inequalities incl. monotonicity + validity on all graphs <=5); it passes the full v6 gate but is killed by C6
B = {
    (2, 2): -1, (3, 6): -4, (3, 38): -4, (4, 14): 4, (4, 74): -4,
    (4, 78): 4, (4, 204): -4, (4, 206): -4, (4, 2254): -4, (5, 30): 4,
    (5, 154): 4, (5, 158): 2, (5, 404): -4, (5, 406): -3, (5, 412): -4,
    (5, 414): 2, (5, 924): 4, (5, 926): -4, (5, 8594): -4, (5, 8598): -2,
    (5, 8606): 4, (5, 8734): 4, (5, 8856): 3, (5, 8858): -4, (5, 8862): 4,
    (5, 9116): 4, (5, 9118): 4, (5, 25374): 4, (5, 25502): -4, (5, 549790): -4,
}

def cycle_masks(n):
    return tuple((1 << ((i - 1) % n)) | (1 << ((i + 1) % n)) for i in range(n))

def path_masks(n):
    m = [0] * n
    for i in range(n - 1):
        m[i] |= 1 << (i + 1); m[i + 1] |= 1 << i
    return tuple(m)

def complement_masks(masks):
    n = len(masks); full = (1 << n) - 1
    return tuple((full ^ masks[i]) & ~(1 << i) for i in range(n))

def empty_masks(n):
    return tuple(0 for _ in range(n))

def petersen_masks():
    m = [0] * 10
    edges = []
    for i in range(5):
        edges.append((i, (i + 1) % 5))
        edges.append((5 + i, 5 + (i + 2) % 5))
        edges.append((i, 5 + i))
    for i, j in edges:
        m[i] |= 1 << j; m[j] |= 1 << i
    return tuple(m)

def strong_masks(A, Bm):
    n, m = len(A), len(Bm)
    out = []
    for i in range(n):
        for j in range(m):
            ra = A[i] | (1 << i); rb = Bm[j] | (1 << j)
            mask = 0
            for i2 in range(n):
                if (ra >> i2) & 1:
                    base = i2 * m
                    for j2 in range(m):
                        if (rb >> j2) & 1 and (i2 != i or j2 != j):
                            mask |= 1 << (base + j2)
            out.append(mask)
    return tuple(out)

def canon(masks):
    n = len(masks); best = None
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

def is_connected(masks):
    n = len(masks)
    if n == 0:
        return True
    seen = 1; stack = [0]
    while stack:
        u = stack.pop()
        m = masks[u] & ~seen
        while m:
            b = m & -m; v = b.bit_length() - 1
            seen |= b; stack.append(v); m ^= b
    return seen == (1 << n) - 1

def connected_T():
    out = {}
    for n in range(2, 6):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for bits in range(1 << len(pairs)):
            m = [0] * n
            for k, (i, j) in enumerate(pairs):
                if (bits >> k) & 1:
                    m[i] |= 1 << j; m[j] |= 1 << i
            m = tuple(m)
            if is_connected(m):
                c = canon(m)
                if c not in out:
                    out[c] = m
    return out

def hom_count(src_masks, tgt_masks, loops=True):
    k = len(src_masks); n = len(tgt_masks)
    allowed = tuple(tgt_masks[v] | (1 << v) for v in range(n)) if loops else tuple(tgt_masks)
    order = []; placed = set(); remaining = set(range(k))
    while remaining:
        v = max(remaining, key=lambda x: (sum(1 for u in placed if (src_masks[u] >> x) & 1), -x))
        order.append(v); placed.add(v); remaining.remove(v)
    pos = {v: i for i, v in enumerate(order)}
    pre = [[pos[u] for u in order[:i] if (src_masks[order[i]] >> u) & 1] for i in range(k)]
    assign = [-1] * k
    def rec(i):
        if i == k:
            return 1
        t = order[i]; cand = (1 << n) - 1
        for j in pre[i]:
            cand &= allowed[assign[order[j]]]
        total = 0
        while cand:
            b = cand & -cand; v = b.bit_length() - 1
            assign[t] = v
            total += rec(i + 1)
            cand ^= b
        assign[t] = -1
        return total
    return rec(0)

def phi_direct(masks, Ts):
    n = len(masks)
    val = Fraction(n)
    for tk, tmask in Ts.items():
        e = B.get(tk, 0)
        if e:
            q = Fraction(hom_count(tmask, masks, loops=True), n)
            val *= q ** e
    return val

def compute_values():
    Ts = connected_T()
    K2 = empty_masks(2); K3 = empty_masks(3); K4 = empty_masks(4)
    C5 = cycle_masks(5); C7 = cycle_masks(7); Cb7 = complement_masks(C7)
    P3 = path_masks(3); C4 = cycle_masks(4); P6 = path_masks(6); C9 = cycle_masks(9); Pet = petersen_masks()
    vals = {}
    for name, gm in (("Kbar_2", K2), ("Kbar_3", K3), ("Kbar_4", K4),
                     ("P3", P3), ("C4", C4), ("P6", P6), ("C9", C9), ("Pet", Pet),
                     ("C5", C5), ("C7", C7), ("Cbar7", Cb7)):
        vals[name] = phi_direct(gm, Ts)
    # exact strong-product multiplicativity
    vals["C5_sq"] = vals["C5"] * vals["C5"]
    vals["C7_sq"] = vals["C7"] * vals["C7"]
    vals["C7_x_Cbar7"] = vals["C7"] * vals["Cbar7"]
    return {k: float(v) for k, v in vals.items()}

def main():
    print(json.dumps({"species": "species2",
                      "candidate_id": "P2-W06-LOOPED-HOM-MONOMIAL-V6-04",
                      "values": compute_values()}))

if __name__ == "__main__":
    main()
