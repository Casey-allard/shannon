#!/usr/bin/env python3
"""Exact maximum independent set alpha(allowed(c)) for all small allowed sets
of the canonical-PS d=10 M=134753 witness.

Small cosets: fibre sizes 8, 19, 26 with allowed sizes 8/16, 28, 43.
Each allowed set is a subset of Z7^5 (≤43 points); the induced C7^5 conflict
graph is built exactly and its MIS solved exactly by a Tomita-style bitset
branch-and-bound (greedy colouring bound -> no floating point, no heuristic
optimality claim).

Outputs: small_allowed_alpha.json
"""
import itertools
import json
import time
from collections import Counter, defaultdict

import an_lib as A

POW = A.POWL


def coords_of_pts(ids):
    return [A.dec(i) for i in ids]


def conflict_adj(ids):
    n = len(ids)
    pts = [A.dec(i) for i in ids]
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if all(min((pts[i][k] - pts[j][k]) % 7, (pts[j][k] - pts[i][k]) % 7) <= 1 for k in range(5)):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def max_independent_set(adj, n):
    """Exact MIS via max clique in complement (Tomita greedy colouring bound)."""
    full = (1 << n) - 1
    comp = [((full ^ (1 << i)) & ~adj[i]) for i in range(n)]
    # greedy clique lower bound
    best = 0
    best_mask = 0
    for start in range(n):
        mask = 1 << start
        size = 1
        avail = comp[start]
        while avail:
            b = avail & -avail
            v = b.bit_length() - 1
            mask |= b
            size += 1
            avail = (avail & comp[v]) & ~mask
        if size > best:
            best, best_mask = size, mask

    def color_sort(P):
        order = []
        bounds = []
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                vb = avail & -avail
                v = vb.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored ^= vb
                avail &= ~vb
                avail &= ~comp[v]
        return order, bounds

    def expand(P, size, chosen):
        nonlocal best, best_mask
        order, bounds = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] <= best:
                return
            v = order[i]
            vb = 1 << v
            if not (P & vb):
                continue
            newP = P & comp[v]
            if newP:
                expand(newP, size + 1, chosen | vb)
            elif size + 1 > best:
                best = size + 1
                best_mask = chosen | vb
            P ^= vb

    expand(full, 0, 0)
    return best, best_mask


def mask_to_list(mask):
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


def main():
    t0 = time.time()
    doc, pts = A.load_witness_arrays("input_witness_d10_M134753_canonicalPS.json")
    an = A.build_anatomy(pts)
    fib = an["fib"]
    used = an["used"]
    al_int = an["allowed_int"]
    al_size = an["allowed_size"]
    small = [c for c in used if len(fib[c]) <= 30]
    print("small cosets:", len(small), "elapsed build", round(time.time() - t0, 2))
    byk = defaultdict(list)
    for c in small:
        byk[len(fib[c])].append(c)
    summary = {}
    for k in sorted(byk):
        cs = byk[k]
        results = []
        alphas = Counter()
        for c in cs:
            ids = A.bits_to_indices(al_int[c])
            assert len(ids) == al_size[c]
            adj = conflict_adj(ids)
            alpha, mask = max_independent_set(adj, len(ids))
            sel = [int(ids[i]) for i in mask_to_list(mask)]
            # exact verification: subset allowed and pairwise independent in Z7^5
            aset = set(int(x) for x in ids)
            assert all(x in aset for x in sel)
            selpts = [A.dec(x) for x in sel]
            assert all(not all(min((selpts[i][kk] - selpts[j][kk]) % 7, (selpts[j][kk] - selpts[i][kk]) % 7) <= 1 for kk in range(5))
                       for i in range(len(sel)) for j in range(i + 1, len(sel)))
            alphas[alpha] += 1
            results.append({"coset_index": int(c), "coset": list(A.dec(c)),
                            "fibre_size": len(fib[c]), "allowed_size": len(ids),
                            "alpha": alpha, "gain_alpha_minus_fibre": alpha - len(fib[c]),
                            "optimal_independent_set": [list(A.dec(x)) for x in sel]})
        maxgain = max(r["gain_alpha_minus_fibre"] for r in results)
        summary[str(k)] = {
            "n_cosets": len(cs),
            "allowed_size_counts": {str(x): y for x, y in sorted(Counter(al_size[c] for c in cs).items())},
            "alpha_counts": {str(x): y for x, y in sorted(alphas.items())},
            "max_gain_alpha_minus_fibre": maxgain,
            "any_improvement": bool(maxgain > 0),
            "results": results,
        }
        print(f"fibre {k}: n={len(cs)} allowed sizes {dict(sorted(Counter(al_size[c] for c in cs).items()))} alpha counts {dict(sorted(alphas.items()))} max gain {maxgain}")
    out = {
        "witness": "input_witness_d10_M134753_canonicalPS.json",
        "method": "exact induced-subgraph MIS (Tomita-style bitset B&B), verified feasible subset of allowed(c)",
        "summary_by_fibre_size": summary,
        "any_small_refill_improvement": any(v["any_improvement"] for v in summary.values()),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open("small_allowed_alpha.json", "w") as f:
        json.dump(out, f, indent=1)
    print("any small refill improvement:", out["any_small_refill_improvement"], "elapsed", out["elapsed_sec"])


if __name__ == "__main__":
    main()
