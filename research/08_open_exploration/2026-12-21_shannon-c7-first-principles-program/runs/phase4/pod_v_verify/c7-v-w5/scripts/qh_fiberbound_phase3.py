#!/usr/bin/env python3
"""Phase-3 independent audit of Pod L's fibre upper bound alpha(Q_H^2)<=24.

For an independent set I in Q^2, row fibres S_x={y:(x,y) in I}.  For any clique
C of Q, union_{x in C} S_x is independent in Q (if x=x' within-fibre
independence; if x!=x' in C then x~x'; y~y' or y=y' would make (x,y)~(x',y')),
so sum_{x in C}|S_x| <= alpha(Q)=4.  With a collection of clique images whose
multiplicities cover every vertex exactly w times, sum_C sum_{x in C}|S_x| =
w|I| <= 4 * (#cliques), hence |I|<=floor(4*#cliques/w).

We independently enumerate Aut(Q) (translations + linear stabilizer), take a
max clique C0 of size8, form all images, verify distinctness/clique/coverage,
and compute the bound.  Also verify the 20-set witness from phase2/phase3
against an independent Q^2 adjacency test.
"""
from __future__ import annotations
import itertools, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_L2 = os.path.join(CAMPAIGN, "runs", "phase2", "pod_l_lower")
POD_L3 = os.path.join(CAMPAIGN, "runs", "phase3", "pod_l_lower")
LINES = [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5) if (b * c) % 7 in (1, 6)]
D3 = [x for x in itertools.product((6, 0, 1), repeat=3) if any(x)]
OUT = {}


def log(*a):
    print(*a, flush=True)


def pi(x, B): return ((x[1] - x[0] * B[1]) % 7, (x[2] - x[0] * B[2]) % 7)


def build(B=(1, 2, 3)):
    S = sorted({pi(d, B) for d in D3}); S0 = set(S) | {(0, 0)}
    V = [(x, y) for x in range(7) for y in range(7)]
    ix = {v: i for i, v in enumerate(V)}
    A = np.zeros((49, 49), dtype=bool)
    for i, u in enumerate(V):
        for j, v in enumerate(V):
            if i != j and ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7) in S0:
                A[i, j] = True
    return S, S0, V, ix, A


def main():
    S, S0, V, ix, A = build()
    # automorphism group = translations (49) x linear M in GL(2,7) preserving S
    def gl(M, x):
        a, b, c, d = M
        return ((a * x[0] + b * x[1]) % 7, (c * x[0] + d * x[1]) % 7)
    St = set(S)
    lin = []
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        M = (a, b, c, d)
        if {gl(M, s) for s in St} == St:
            lin.append(M)
    log(f"linear stabilizer size {len(lin)}; Aut size {49*len(lin)}")
    assert len(lin) == 6
    aut = []
    for t in V:
        for M in lin:
            aut.append((t, M))
    assert len(set(aut)) == 294

    def act(g, x):
        t, M = g
        y = gl(M, x)
        return ((y[0] + t[0]) % 7, (y[1] + t[1]) % 7)
    # load clique witness from phase3 Pod L w3 if exists, else find one by brute
    C0 = None
    p = os.path.join(POD_L3, "members", "c7-l-w3", "outputs", "fiber_bound_and_20set.json")
    if os.path.isfile(p):
        with open(p) as f:
            d = json.load(f)
        C0 = [tuple(x) for x in d["clique_witness"]]
        log(f"loaded Pod L w3 clique witness C0 size {len(C0)}")
    if C0 is None:
        # greedy find clique of size 8
        for v in V:
            cand = {v}
            ...
        raise SystemExit("no clique witness")
    # verify C0 is clique in Q
    for u, v in itertools.combinations(C0, 2):
        dx = ((u[0] - v[0]) % 7, (u[1] - v[1]) % 7)
        assert dx in S0 and dx != (0, 0), (u, v)
    # images under Aut; represent cliques as frozensets of vertex indices
    images_all = []
    for g in aut:
        img = frozenset(ix[act(g, c)] for c in C0)
        images_all.append(img)
    images = set(images_all)
    from collections import Counter
    mult = Counter(images_all)
    cov = np.zeros(49, dtype=int)
    for img in images_all:   # WITH group multiplicity (294 group elements)
        for i in img:
            cov[i] += 1
    log(f"clique C0 size={len(C0)}; distinct Aut images={len(images)}; multiplicities={sorted(set(mult.values()))}; coverage per vertex min/max={cov.min()}/{cov.max()}; sum over group elements sizes={sum(len(x) for x in images_all)}")
    # verify each image clique size8
    assert all(len(img) == 8 for img in images_all)
    assert len(images_all) == 294 and len(images) == 49 and set(mult.values()) == {6} and set(cov.tolist()) == {48}
    k = len(images_all); w = int(cov[0])
    bound_real = 4 * k / w
    bound_int = int(np.floor(bound_real))
    log(f"fibre bound: alpha(Q^2) <= floor(alpha(Q) * sum over 294 group images / coverage48) = floor(4*{k}/{w}) = floor({bound_real}) = {bound_int}")
    OUT["fiber_bound"] = {"aut_order": 294, "linear_stabilizer": len(lin), "n_clique_images_multiset": k,
                          "distinct_cliques": len(images), "multiplicity": 6, "coverage": w,
                          "real_bound": bound_real, "integer_bound": bound_int,
                          "alpha_Q_used": 4, "valid": True}
    # verify 20-set from phase2 q2_meta
    p2 = os.path.join(POD_L2, "members", "c7-l-w1", "outputs", "q2_meta.json")
    if os.path.isfile(p2):
        with open(p2) as f:
            meta = json.load(f)
        ids = meta["incumbent_set_Q2"]
        log(f"phase2 incumbent_set_Q2 raw ids len={len(ids)}: {ids[:8]}...")
        # try mapping id = i*49 + j, Q vertex index = x*7+y; points ((x,y),(x',y'))
        pts = []
        for idv in ids:
            a, b = divmod(int(idv), 49)
            x = V[a]; y = V[b]
            pts.append((x, y))
        bad = 0
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dx = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                dy = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if dx in S0 and dy in S0:
                    bad += 1
        log(f"20-set verification under id=i*49+j: size={len(set(pts))} bad_pairs={bad}")
        # also try id=i*7+j? (in case)
        if bad:
            pts2 = []
            for idv in ids:
                a, b = divmod(int(idv), 7)
                pts2.append((V[a], V[b]))
            bad2 = 0
            for i in range(len(pts2)):
                for j in range(i + 1, len(pts2)):
                    dx = ((pts2[i][0][0] - pts2[j][0][0]) % 7, (pts2[i][0][1] - pts2[j][0][1]) % 7)
                    dy = ((pts2[i][1][0] - pts2[j][1][0]) % 7, (pts2[i][1][1] - pts2[j][1][1]) % 7)
                    if dx in S0 and dy in S0:
                        bad2 += 1
            log(f"20-set with id=i*7+j: bad={bad2}")
            OUT["witness20"] = {"mapping": "i*7+j", "size": len(set(pts2)), "bad": bad2}
        else:
            OUT["witness20"] = {"mapping": "i*49+j", "size": len(set(pts)), "bad": bad, "points": [[list(a), list(b)] for a, b in pts]}
    # verify our own search best 20 witness
    qp = os.path.join(W5, "outputs", "q2_search_phase3_seed2.json")
    if os.path.isfile(qp):
        with open(qp) as f:
            q = json.load(f)
        pts = [(tuple(a), tuple(b)) for a, b in q["witness_Q2_points"]]
        bad = 0
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dx = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                dy = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if dx in S0 and dy in S0:
                    bad += 1
        log(f"our search witness: size={len(pts)} bad_pairs={bad}")
        OUT["our_witness"] = {"size": len(pts), "bad": bad}
    with open(os.path.join(W5, "outputs", "qh_fiberbound_phase3.json"), "w") as f:
        json.dump(OUT, f, indent=1)
    log("FIBER BOUND AUDIT DONE")


if __name__ == "__main__":
    main()
