#!/usr/bin/env python3
"""Exploration: exact automorphism groups / orbits / independent sets for gate graphs."""
from __future__ import annotations
import itertools, json, sys, time
import numpy as np


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def complement(A):
    n = A.shape[0]
    C = ~A.copy(); np.fill_diagonal(C, False); return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool); Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb); np.fill_diagonal(M, False); return M


def gate_graphs():
    C5 = cycle(5); C7 = cycle(7); C7b = complement(C7)
    return {
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


def automorphisms(A):
    """Enumerate all automorphisms of small graph A via bitset backtracking."""
    n = A.shape[0]
    A = np.asarray(A, dtype=bool)
    row = [0] * n
    for i in range(n):
        m = 0
        for j in np.flatnonzero(A[i]):
            m |= 1 << int(j)
        row[i] = m
    deg = [bin(row[i]).count("1") for i in range(n)]
    full = (1 << n) - 1
    autos = []
    mapping = [-1] * n
    used_mask = 0

    def rec(depth, mapped_mask, img_mapped_mask, mapped_list):
        if depth == n:
            autos.append(tuple(mapping))
            return
        # choose unmapped u with max mapped-neighbor count (most constrained)
        best_u = -1; best_cnt = -1
        for u in range(n):
            if mapping[u] != -1:
                continue
            cnt = bin(row[u] & mapped_mask).count("1")
            if cnt > best_cnt:
                best_cnt = cnt; best_u = u
        u = best_u
        # image-space signature of u's adjacency to mapped vertices
        img_sig = 0
        sig = row[u] & mapped_mask
        # build img_sig via mapping
        x = sig
        while x:
            b = x & -x; w = b.bit_length() - 1
            img_sig |= 1 << mapping[w]
            x &= ~b
        # candidates v: same degree, unmapped, (row[v]&img_mapped_mask)==img_sig
        cm = 0
        for v in range(n):
            if not (used_mask >> v) & 1 and deg[v] == deg[u]:
                if (row[v] & img_mapped_mask) == img_sig:
                    cm |= 1 << v
        while cm:
            b = cm & -cm; v = b.bit_length() - 1
            cm &= ~b
            mapping[u] = v
            rec(depth + 1, mapped_mask | (1 << u), img_mapped_mask | (1 << v), mapped_list + [u])
            mapping[u] = -1

    rec(0, 0, 0, [])
    return autos


def independent_sets(A, target=None):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def rec(cand, chosen):
        if target is not None and len(chosen) == target:
            out.append(tuple(chosen)); return
        if target is None and not cand:
            out.append(tuple(chosen)); return
        if target is not None and len(chosen) + cand.bit_count() < target:
            return
        c = cand
        while c:
            b = c & -c; v = b.bit_length() - 1
            rec(cand & ~nbr[v] & ~b, chosen + [v])
            cand &= ~b
            c &= ~b

    rec((1 << n) - 1, [])
    return out


if __name__ == "__main__":
    G = gate_graphs()
    which = sys.argv[1:] if len(sys.argv) > 1 else list(G)
    out = {}
    for name in which:
        A = G[name]
        n = A.shape[0]
        t0 = time.time()
        autos = automorphisms(A)
        dt = time.time() - t0
        print(f"=== {name}: n={n}, edges={int(A.sum()//2)}, |Aut|={len(autos)} ({dt:.2f}s)", flush=True)
        # vertex orbits
        seen = set(); vorb = []
        for x in range(n):
            if x in seen: continue
            o = {g[x] for g in autos}; seen |= o; vorb.append(sorted(o))
        print("  vertex orbits:", len(vorb), "sizes", [len(o) for o in vorb], flush=True)
        stab = [g for g in autos if g[0] == 0]
        seen = set(); sub = []
        for x in range(n):
            if x in seen: continue
            o = {g[x] for g in stab}; seen |= o; sub.append(sorted(o))
        print("  |Stab(0)| =", len(stab), "suborbits:", [(len(o), o) for o in sub], flush=True)
        # orbitals
        seen = set(); orbs = []
        for i in range(n):
            for j in range(n):
                if (i, j) in seen: continue
                o = {(g[i], g[j]) for g in autos}; seen |= o; orbs.append(o)
        adj_o = [o for o in orbs if next(iter(o))[0] != next(iter(o))[1] and A[next(iter(o))]]
        non_o = [o for o in orbs if next(iter(o))[0] != next(iter(o))[1] and not A[next(iter(o))]]
        print(f"  orbitals total={len(orbs)}, off-diag={len(adj_o)+len(non_o)}, adj={len(adj_o)}, nonadj={len(non_o)}")
        print("   adj orbital sizes:", sorted(len(o) for o in adj_o), flush=True)
        print("   nonadj orbital sizes:", sorted(len(o) for o in non_o), flush=True)
        out[name] = {
            "n": n, "edges": int(A.sum() // 2), "aut_order": len(autos),
            "vertex_orbits": [len(o) for o in vorb],
            "suborbits": [len(o) for o in sub],
            "num_orbitals": len(orbs), "num_adj_orbitals": len(adj_o),
            "num_nonadj_orbitals": len(non_o),
            "adj_orbital_sizes": sorted(len(o) for o in adj_o),
            "nonadj_orbital_sizes": sorted(len(o) for o in non_o),
        }
    print(json.dumps(out, indent=2))
