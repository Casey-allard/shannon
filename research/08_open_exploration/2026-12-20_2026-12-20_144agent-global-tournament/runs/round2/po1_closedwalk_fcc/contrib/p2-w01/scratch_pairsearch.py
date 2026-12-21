#!/usr/bin/env python3
"""Orbit-reduced vertex-pair search for tensor-closure violations on n<=5 graphs.

Uses a fast bitset branch-and-bound weighted independent set to evaluate
  max_{I indep in G boxtimes H} sum_{(u,v) in I} b_u c_v
for every pair of orbit representatives (b,c) of vertices of C(G), C(H).
"""
from __future__ import annotations
import itertools, json, time, sys
import numpy as np
import importlib.util
spec = importlib.util.spec_from_file_location("sv", "scratch_vertices.py")
sv = importlib.util.module_from_spec(spec); spec.loader.exec_module(sv)

TOL = 1e-9


class FastMWIS:
    def __init__(self, A):
        n = A.shape[0]
        self.n = n
        self.nbr = [0] * n
        for i in range(n):
            m = 0
            row = A[i]
            for j in range(n):
                if row[j]:
                    m |= 1 << j
            self.nbr[i] = m
        self.calls = 0

    def solve(self, w):
        n = self.n
        nbr = self.nbr
        w = list(map(float, w))
        best = 0.0
        best_mask = 0
        # order vertices by decreasing weight for better branching
        order = sorted(range(n), key=lambda i: -w[i])
        remap = {v: k for k, v in enumerate(order)}
        nb2 = [0] * n
        for k, v in enumerate(order):
            m = nbr[v]
            mm = 0
            while m:
                b = m & -m
                u = b.bit_length() - 1
                m &= ~b
                mm |= 1 << remap[u]
            nb2[k] = mm
        w2 = [w[v] for v in order]

        # simple memo? no. recursion with upper bound via sum of candidates
        def rec(cand, cur, mask):
            nonlocal best, best_mask
            self.calls += 1
            if cur > best:
                best = cur
                best_mask = mask
            if cand == 0:
                return
            # upper bound
            s = cur
            c = cand
            while c:
                b = c & -c
                s += w2[b.bit_length() - 1]
                c &= ~b
            if s <= best + 1e-12:
                return
            # branch on highest weight vertex in cand (lowest bit in order)
            b = cand & -cand
            v = b.bit_length() - 1
            rec(cand & ~nb2[v] & ~b, cur + w2[v], mask | (1 << v))
            rec(cand & ~b, cur, mask)

        rec((1 << n) - 1, 0.0, 0)
        # decode mask
        S = [order[k] for k in range(n) if (best_mask >> k) & 1]
        return best, S


def orbit_reps(verts, n, A):
    perms = []
    for p in itertools.permutations(range(n)):
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] != A[p[i], p[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            perms.append(p)
    seen = set()
    reps = []
    # precompute action matrices lazily
    for i in range(len(verts)):
        if i in seen:
            continue
        orb = set()
        b = verts[i]
        for p in perms:
            b2 = np.zeros(n)
            for v in range(n):
                b2[p[v]] = b[v]
            d = np.max(np.abs(verts - b2), axis=1)
            js = np.where(d < 1e-7)[0]
            orb.update(int(j) for j in js)
        seen |= orb
        reps.append(i)
    return reps


def main():
    t0 = time.time()
    graphs = sv.all_unlabeled(5)
    V = np.load("scratch_enum5_verts.npz")
    data = []
    for idx, (n, A) in enumerate(graphs):
        verts = V[f"v{idx}"]
        reps = orbit_reps(verts, n, A)
        data.append({"idx": idx, "n": n, "A": A, "verts": verts, "reps": reps,
                     "w": sv.weights(A)})
    print("loaded, total reps", sum(len(d["reps"]) for d in data), "t=%.1f" % (time.time() - t0), flush=True)

    # optional restricted graph set via argument list of indices
    if len(sys.argv) > 1:
        sel = set(int(x) for x in sys.argv[1].split(","))
        data = [d for d in data if d["idx"] in sel]
    best_hits = []
    n_pairs = 0
    n_tests = 0
    for ai in range(len(data)):
        for bi in range(ai, len(data)):
            x, y = data[ai], data[bi]
            Aprod = sv.strong_product(x["A"], y["A"])
            fm = FastMWIS(Aprod)
            mx = 0.0; arg = None
            rx, ry = x["reps"], y["reps"]
            if ai == bi:
                pairs = [(rx[i], rx[j]) for i in range(len(rx)) for j in range(i, len(rx))]
            else:
                pairs = [(i, j) for i in rx for j in ry]
            for (bi_, ci_) in pairs:
                b = x["verts"][bi_]
                c = y["verts"][ci_]
                wp = np.outer(b, c).reshape(-1)
                val, S = fm.solve(wp)
                n_tests += 1
                if val > mx:
                    mx = val; arg = (bi_, ci_, S)
                if val > 1.0 + 1e-7:
                    print("VIOLATION val=%.10f Gidx%d Hidx%d b=%s c=%s S=%s" %
                          (val, x["idx"], y["idx"], bi_, ci_, S), flush=True)
                    best_hits.append((val, x["idx"], y["idx"], bi_, ci_, S))
                    break
            n_pairs += 1
            if n_pairs % 100 == 0:
                print("pairs %d tests %d calls %d t=%.1f maxlast=%.6f" %
                      (n_pairs, n_tests, fm.calls, time.time() - t0, mx), flush=True)
            if best_hits:
                break
        if best_hits:
            break
    print("done pairs", n_pairs, "tests", n_tests, "hits", len(best_hits), "t=%.1f" % (time.time() - t0), flush=True)
    if best_hits:
        print("TOP", best_hits[0][:5])
    json.dump({"hits": best_hits, "pairs": n_pairs, "tests": n_tests,
               "elapsed": time.time() - t0}, open("scratch_pairsearch_out.json", "w"), indent=2)


if __name__ == "__main__":
    main()
