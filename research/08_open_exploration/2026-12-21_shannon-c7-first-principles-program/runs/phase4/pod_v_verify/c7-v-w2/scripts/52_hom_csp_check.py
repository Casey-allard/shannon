#!/usr/bin/env python3
"""Independent exact CSP check: is there a graph homomorphism Q[R] -> complement(Q)
for the unique size-23 row-fibre support R (up to Aut(Q))?  Labels y_x in V(Q)
must satisfy: x~_{Q[R]} x' => y_x, y_x' distinct non-adjacent in Q (difference
not in S0=S union {0}).  If UNSAT, no size-23 independent set exists in Q^2
(because for an independent set with row support R, edges of Q[R] must map to
non-adjacent columns; non-adjacent rows impose no constraint, so this CSP is
exactly the necessary/sufficient condition for extending support R).

Implemented from scratch: bitmask AC-3 + MRV backtracking. Also tries a second
support from the same orbit to confirm invariance.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE) + "/outputs"
spec = importlib.util.spec_from_file_location("q", os.path.join(HERE, "40_qh_verify.py"))
q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)
Aq = q.build_Q((1, 2, 3))
S = set(q.quotient_S((1, 2, 3)))
S0 = S | {(0, 0)}
verts = [(a, b) for a in range(7) for b in range(7)]
idx = {v: i for i, v in enumerate(verts)}


def solve_support(R):
    R = list(R)
    m = len(R)
    nn = [[] for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if Aq[R[i], R[j]]:
                nn[i].append(j)
                nn[j].append(i)
    edges = sum(len(x) for x in nn) // 2
    # allowed mask per label y: y' with (y'-y) not in S0 and y'!=y (y'!=y automatic as 0 in S0)
    allowed = []
    for yi in range(49):
        vy = verts[yi]
        mask = 0
        for yj in range(49):
            d = ((verts[yj][0] - vy[0]) % 7, (verts[yj][1] - vy[1]) % 7)
            if d not in S0:
                mask |= 1 << yj
        allowed.append(mask)
    full = (1 << 49) - 1
    dom = [full] * m
    nodes = [0]

    def propagate(dom, queue):
        while queue:
            i, j = queue.pop()
            # keep labels y in dom[i] having at least one support y' in dom[j]
            d = dom[i]
            nd = 0
            dj = dom[j]
            # precompute union of allowed[y] intersects dj for y in d
            t = d
            while t:
                low = t & -t
                y = low.bit_length() - 1
                t ^= low
                if allowed[y] & dj:
                    nd |= low
            if nd != d:
                dom[i] = nd
                if nd == 0:
                    return False
                for h in nn[i]:
                    if h != j:
                        queue.append((h, i))
        return True

    # initial AC-3
    queue = []
    for i in range(m):
        for j in nn[i]:
            queue.append((i, j))
    if not propagate(dom, queue):
        return {"support": R, "edges": edges, "sat": False, "nodes": 0, "time": 0.0}
    t0 = time.time()

    def dfs(dom):
        nodes[0] += 1
        best = -1
        bd = 100
        for i in range(m):
            c = dom[i].bit_count()
            if c == 0:
                return None
            if c > 1 and c < bd:
                bd = c
                best = i
        if best == -1:
            return [((dom[i] & -dom[i]).bit_length() - 1) for i in range(m)]
        d = dom[best]
        # order by value: try all
        while d:
            low = d & -d
            y = low.bit_length() - 1
            d ^= low
            nd = dom[:]
            nd[best] = 1 << y
            qq = []
            for h in nn[best]:
                qq.append((h, best))
                qq.append((best, h))
            if propagate(nd, qq):
                res = dfs(nd)
                if res is not None:
                    return res
        return None

    sol = dfs(dom)
    return {"support": R, "edges": edges, "sat": sol is not None, "nodes": nodes[0],
            "time": time.time() - t0, "solution": sol}


def main():
    # my witness support R from 43
    w = json.load(open("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase3/pod_v_verify/c7-v-w2/outputs/43_rowcount_ilp.json"))["m"]
    R1 = [i for i, x in enumerate(w) if x]
    # a support from w4 orbit (different representative) for invariance check
    P4 = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_l_lower/members/c7-l-w4/outputs/size23_orbit.json"
    orb = json.load(open(P4))["supports"]
    R2 = orb[0]
    print("support R1", R1, "size", len(R1), flush=True)
    r1 = solve_support(R1)
    print("R1:", {k: v for k, v in r1.items() if k not in ("support", "solution")}, flush=True)
    print("support R2", R2, "size", len(R2), flush=True)
    r2 = solve_support(R2)
    print("R2:", {k: v for k, v in r2.items() if k not in ("support", "solution")}, flush=True)
    out = {"R1": r1, "R2": r2}
    with open(os.path.join(OUT, "52_hom_csp_check.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote outputs/52_hom_csp_check.json")


if __name__ == "__main__":
    main()
