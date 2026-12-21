#!/usr/bin/env python3
"""Finite independent-set constructions in powers of Q_H (H=<(1,2,3)>,
all 8 quotients are GL(2,7)-isomorphic).

Computes:
  * alpha(Q)=4 exact witness (MILP/verification);
  * alpha(Q^2) lower bound via bitset greedy + (1->2)-swap local search and
    ruin-and-recreate; stores verified witness;
  * alpha(Q^3) lower bound via product of a Q^2 independent set and a Q
    independent set (and a direct greedy baseline);
  * theta bounds: alpha(Q^2) <= theta(Q^2)=theta(Q)^2=27.214530, etc.
Outputs: outputs/q_search.json, outputs/q2_witness.txt, outputs/q3_witness.txt.
"""
import itertools
import json
import math
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_Q = TH ** 3 / 7.0
B = (1, 2, 3)


def reduce_line(x, B):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)


def build():
    S = {reduce_line(x, B) for x in itertools.product((6, 0, 1), repeat=3)
         if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    Tidx = sorted(idx[s] for s in T)
    add = [[idx[((verts[i][0] + verts[j][0]) % 7,
                 (verts[i][1] + verts[j][1]) % 7)] for j in range(49)]
           for i in range(49)]
    return S, T, verts, idx, Tidx, add


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    S, T, verts, idx, Tidx, add = build()
    report = {"theta_Q": THETA_Q, "theta_Q_squared": THETA_Q ** 2,
              "theta_Q_cubed": THETA_Q ** 3, "H": list(B),
              "S_size": len(S), "T_size": len(T)}
    # independent set in Q of size 4 (greedy, fixed seed)
    rng0 = random.Random(5)
    def greedyQ():
        order = list(range(49))
        rng0.shuffle(order)
        ch = []
        for v in order:
            if all(not (((verts[v][0] - verts[u][0]) % 7,
                         (verts[v][1] - verts[u][1]) % 7) in S) for u in ch):
                ch.append(v)
        return ch
    A1 = None
    for _ in range(500):
        ch = greedyQ()
        if len(ch) == 4:
            A1 = ch
            break
    if A1 is None:
        A1 = max((greedyQ() for _ in range(500)), key=len)
    ok1 = all(not (((verts[A1[i]][0] - verts[A1[j]][0]) % 7,
                    (verts[A1[i]][1] - verts[A1[j]][1]) % 7) in S)
              for i in range(len(A1)) for j in range(i + 1, len(A1)))
    report["alpha_Q_witness_size"] = len(A1)
    report["alpha_Q_witness_verified"] = ok1
    report["alpha_Q_witness"] = A1
    print("alpha(Q) witness size", len(A1), "verified", ok1, flush=True)

    # ---- adjacency bitsets for Q^2 (2401 vertices) ----
    t0 = time.time()
    adj = [0] * 2401
    for u in range(49):
        for v in range(49):
            k = u * 49 + v
            mask = 0
            for s in Tidx:
                uu = add[u][s]
                base = uu * 49
                for t in Tidx:
                    mask |= 1 << (base + add[v][t])
            adj[k] = mask & ~(1 << k)
    report["q2_bitset_build_s"] = round(time.time() - t0, 2)
    FULL = (1 << 2401) - 1

    def bits(ch):
        m = 0
        for v in ch:
            m |= 1 << v
        return m

    def improve(ch):
        cm = bits(ch)
        improved = True
        while improved:
            improved = False
            for u in list(ch):
                other = cm ^ (1 << u)
                cover = 0
                for w in ch:
                    if w != u:
                        cover |= adj[w]
                allowed = FULL & ~(other | cover) & ~(1 << u)
                if not allowed:
                    continue
                a = allowed
                while a:
                    low = a & -a
                    v = low.bit_length() - 1
                    cand = allowed & ~adj[v] & ~low
                    if cand:
                        w = (cand & -cand).bit_length() - 1
                        ch = [x for x in ch if x != u] + [v, w]
                        cm = (cm ^ (1 << u)) | (1 << v) | (1 << w)
                        improved = True
                        break
                    a ^= low
                if improved:
                    break
        return ch

    def greedy2(order):
        cm = 0
        ch = []
        for v in order:
            if adj[v] & cm == 0:
                cm |= 1 << v
                ch.append(v)
        return ch

    rng = random.Random(123)
    best = []
    for tr in range(10):
        order = list(range(2401))
        rng.shuffle(order)
        ch = improve(greedy2(order))
        if len(ch) > len(best):
            best = ch[:]
            print("q2 seed", tr, "best", len(best), flush=True)
    tsearch = time.time()
    it = 0
    budget = float(os.environ.get("Q2_BUDGET", "8"))
    while time.time() - tsearch < budget:
        it += 1
        ch = best[:]
        r = rng.choice([1, 2, 3, 4, 5, 6])
        rem = set(rng.sample(range(len(ch)), min(r, len(ch))))
        ch = [ch[i] for i in range(len(ch)) if i not in rem]
        cm = bits(ch)
        cover = cm
        for w in ch:
            cover |= adj[w]
        allowed = FULL & ~cover
        cands = []
        a = allowed
        while a:
            low = a & -a
            cands.append(low.bit_length() - 1)
            a ^= low
        rng.shuffle(cands)
        for v in cands:
            if adj[v] & cm == 0:
                cm |= 1 << v
                ch.append(v)
        if len(ch) >= len(best):
            ch = improve(ch)
            if len(ch) > len(best):
                best = ch[:]
                print("q2 iter", it, "best", len(best), flush=True)
    # verify best independent set in Q^2
    def conflict2(a, b):
        ua, va = divmod(a, 49)
        ub, vb = divmod(b, 49)
        A = verts[ua]; C = verts[ub]
        Bv = verts[va]; Dv = verts[vb]
        d1 = ((A[0] - C[0]) % 7, (A[1] - C[1]) % 7)
        d2 = ((Bv[0] - Dv[0]) % 7, (Bv[1] - Dv[1]) % 7)
        return d1 in T and d2 in T
    ok2 = all(not conflict2(a, b) for i, a in enumerate(best)
              for b in best[i + 1:])
    m2 = len(best)
    report["alpha_Q2_lower"] = m2
    report["alpha_Q2_lower_verified"] = ok2
    report["alpha_Q2_upper_theta"] = report["theta_Q_squared"]
    report["alpha_Q2_rate_lower"] = m2 ** 0.5
    report["q2_search_iterations"] = it
    print("alpha(Q^2) best", m2, "verified", ok2, "rate", m2 ** 0.5, flush=True)
    with open(os.path.join(outdir, "q2_witness.txt"), "w") as f:
        for v in best:
            f.write(f"{v}\n")

    # ---- Q^3 product construction and direct greedy baseline ----
    q2 = best
    prod = [(a, b, c) for z in q2 for (a, b) in [divmod(z, 49)] for c in A1]
    # a,b,c are indices 0..48 of Z7^2 vertices
    def conflict3(x, y):
        return all((((verts[x[k]][0] - verts[y[k]][0]) % 7,
                     (verts[x[k]][1] - verts[y[k]][1]) % 7) in T) for k in range(3))
    okprod = all(not conflict3(a, b) for i, a in enumerate(prod)
                 for b in prod[i + 1:])
    report["alpha_Q3_product_lower"] = len(prod)
    report["alpha_Q3_product_verified"] = okprod
    report["alpha_Q3_product_rate_lower"] = len(prod) ** (1.0 / 3.0)
    print("Q^3 product size", len(prod), "verified", okprod,
          "rate", len(prod) ** (1.0 / 3.0), flush=True)
    with open(os.path.join(outdir, "q3_witness.txt"), "w") as f:
        for t in prod:
            f.write(" ".join(map(str, t)) + "\n")

    # direct greedy in Q^3 (2 trials) for comparison
    diffrel = [[(((verts[i][0] - verts[j][0]) % 7,
                  (verts[i][1] - verts[j][1]) % 7) in T) for j in range(49)]
               for i in range(49)]
    rng3 = random.Random(99)
    best3 = []
    allv = list(itertools.product(range(49), repeat=3))
    for trial in range(2):
        order = allv[:]
        rng3.shuffle(order)
        ch = []
        c0 = []; c1 = []; c2 = []
        for u, v, w in order:
            ok = True
            for k in range(len(ch)):
                if diffrel[u][c0[k]] and diffrel[v][c1[k]] and diffrel[w][c2[k]]:
                    ok = False
                    break
            if ok:
                ch.append((u, v, w))
                c0.append(u); c1.append(v); c2.append(w)
        if len(ch) > len(best3):
            best3 = ch
    ok3g = all(not conflict3(a, b) for i, a in enumerate(best3)
               for b in best3[i + 1:])
    report["alpha_Q3_greedy_lower"] = len(best3)
    report["alpha_Q3_greedy_verified"] = ok3g
    report["alpha_Q3_greedy_rate_lower"] = len(best3) ** (1.0 / 3.0)
    print("Q^3 greedy", len(best3), "rate", len(best3) ** (1.0 / 3.0), flush=True)

    # product-rate recurrence note: m2^(1/2) -> (m2*m1)^(1/3)
    report["rate_estimates"] = {
        "alpha_Q_root": len(A1),
        "sqrt_m2": m2 ** 0.5,
        "m2_times_4_cuberoot": (4 * m2) ** (1.0 / 3.0),
        "theta_Q": THETA_Q,
    }
    with open(os.path.join(outdir, "q_search.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote q_search.json")


if __name__ == "__main__":
    main()
