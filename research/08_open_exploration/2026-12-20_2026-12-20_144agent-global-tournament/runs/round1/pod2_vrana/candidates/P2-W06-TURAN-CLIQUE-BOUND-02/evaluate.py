#!/usr/bin/env python3
"""P2-W06-TURAN-CLIQUE-BOUND-02 (Species 2 evaluator, gate v6).

For k=4, let i_k(G) be the number of independent k-sets of G (equivalently
hom(K_k, Gbar)/k!).  The continuous Turan/clique bound
    C(x,k) = i_k(G),  x >= k-1
satisfies alpha(G) = omega(Gbar) <= x because Gbar has i_k(G) k-cliques; if i_k=0
set x=k-1.  Define phi(G) = min(n(G), x).  Then alpha(G) <= phi(G) for every G,
phi(K1)=1, phi(Kbar_m)=m, but phi is NOT strong-product submultiplicative.
All independent-set counts are exact integers; x is found by 200-step bisection.
"""
from __future__ import annotations
import json, math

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
    m = [0] * 10; edges = []
    for i in range(5):
        edges += [(i, (i + 1) % 5), (5 + i, 5 + (i + 2) % 5), (i, 5 + i)]
    for i, j in edges:
        m[i] |= 1 << j; m[j] |= 1 << i
    return tuple(m)

def strong_masks(A, B):
    n, m = len(A), len(B); out = []
    for i in range(n):
        for j in range(m):
            ra = A[i] | (1 << i); rb = B[j] | (1 << j); mask = 0
            for i2 in range(n):
                if (ra >> i2) & 1:
                    base = i2 * m
                    for j2 in range(m):
                        if (rb >> j2) & 1 and (i2 != i or j2 != j):
                            mask |= 1 << (base + j2)
            out.append(mask)
    return tuple(out)

def count_indep_k(masks, k=4):
    n = len(masks)
    def rec(cand, left):
        if left == 0:
            return 1
        if cand.bit_count() < left:
            return 0
        tot = 0; c = cand
        while c:
            b = c & -c; v = b.bit_length() - 1
            higher = cand & ~((1 << (v + 1)) - 1)
            tot += rec(higher & ~masks[v], left - 1)
            c ^= b
        return tot
    return rec((1 << n) - 1, k)

def choose4(x):
    return x * (x - 1) * (x - 2) * (x - 3) / 24.0

def turan_bound(masks, k=4):
    n = len(masks)
    ik = count_indep_k(masks, k)
    if ik == 0:
        x = float(k - 1)
    else:
        lo, hi = float(k - 1), float(max(n, k))
        # C(hi,k) >= ik always since ik <= C(n,k)
        for _ in range(200):
            mid = (lo + hi) / 2.0
            if choose4(mid) < ik:
                lo = mid
            else:
                hi = mid
        x = (lo + hi) / 2.0
    return min(float(n), x)

def compute_values():
    C5 = cycle_masks(5); C7 = cycle_masks(7); Cb7 = complement_masks(C7)
    graphs = {
        "Kbar_2": empty_masks(2), "Kbar_3": empty_masks(3), "Kbar_4": empty_masks(4),
        "P3": path_masks(3), "C4": cycle_masks(4), "P6": path_masks(6),
        "C9": cycle_masks(9), "Pet": petersen_masks(),
        "C5": C5, "C7": C7, "Cbar7": Cb7,
        "C5_sq": strong_masks(C5, C5),
        "C7_sq": strong_masks(C7, C7),
        "C7_x_Cbar7": strong_masks(C7, Cb7),
    }
    return {k: turan_bound(g) for k, g in graphs.items()}

def main():
    print(json.dumps({"species": "species2",
                      "candidate_id": "P2-W06-TURAN-CLIQUE-BOUND-02",
                      "values": compute_values()}))

if __name__ == "__main__":
    main()
