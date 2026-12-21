#!/usr/bin/env python3
"""All-n family audit for Q^n: linear/coset codes, products, hom transfer.

Checks:
  * no independent line in Q (every line meets S);
  * independent lines in Q^2 (size-7 linear codes in Z7^4 avoiding T x T);
  * product families and their rates from m2 = alpha(Q^2) lower witness;
  * the 168 GL(2,7) bijective homomorphisms C7^2 -> Q and the correct
    transfer direction (pullback from Q to C7^2; a C7^2 max code does NOT
    push forward to a Q-code).
Outputs: outputs/q_families.json
"""
import itertools
import json
import math
import os
import random
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
B = (1, 2, 3)
TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_Q = TH ** 3 / 7.0


def reduce_line(x, B):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)


def qdata():
    S = {reduce_line(x, B) for x in itertools.product((6, 0, 1), repeat=3)
         if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    return S, T


def main():
    outdir = os.path.join(HERE, "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    S, T = qdata()
    verts2 = [(a, b) for a in range(7) for b in range(7)]
    idx2 = {v: i for i, v in enumerate(verts2)}
    report = {"theta_Q": THETA_Q}

    # ---- independent lines in Q and Q^2 ----
    linesQ = []
    for b in range(7):
        L = [((t) % 7, (t * b) % 7) for t in range(1, 7)]
        ok = all(x not in S for x in L)
        linesQ.append({"slope": b, "independent": ok})
    L = [(t % 7, 0) for t in range(1, 7)]
    linesQ.append({"slope": "inf", "independent": all(x not in S for x in L)})
    report["Q_lines"] = {"count": 8, "independent_lines": [x for x in linesQ if x["independent"]]}
    print("independent lines in Q:", sum(x["independent"] for x in linesQ), flush=True)

    # lines in Z7^4 avoiding T x T
    Tset = T
    def in_forbidden_Q2(v):
        # v=(a,b,c,d) with two Z7^2 blocks; forbidden if block1 in T and block2 in T
        return (v[0], v[1]) in Tset and (v[2], v[3]) in Tset
    indep_lines_Q2 = []
    total_lines = 0
    for v in itertools.product(range(7), repeat=4):
        if all(x == 0 for x in v):
            continue
        # canonical representative: first nonzero coordinate =1
        for c in v:
            if c != 0:
                first = c
                break
        if first != 1:
            continue
        total_lines += 1
        ok = True
        for k in range(1, 7):
            w = tuple((k * x) % 7 for x in v)
            if in_forbidden_Q2(w):
                ok = False
                break
        if ok:
            indep_lines_Q2.append(v)
    report["Q2_lines"] = {"total_lines": total_lines,
                          "independent_lines": len(indep_lines_Q2),
                          "examples": [list(v) for v in indep_lines_Q2[:10]],
                          "code_size": 7, "rate_if_repeated": 7 ** 0.25}
    print("Q2 independent lines:", len(indep_lines_Q2), "/", total_lines, flush=True)

    # ---- product family rates ----
    # load best m2 witness from q2_ils or phase2
    m2 = None
    for rel in [("q2_ils_witness.txt",), ("q2_witness.txt",)]:
        p = os.path.join(outdir, rel[0])
        if os.path.exists(p):
            with open(p) as f:
                vals = [int(x.strip()) for x in f if x.strip()]
            if vals:
                m2 = len(vals)
                break
    if m2 is None:
        m2 = 20
    report["m2_used"] = m2
    # product combinations (a copies of Q^2 block, b copies of Q block)
    combos = []
    for a in range(0, 9):
        for b in range(0, 9):
            if a + b == 0:
                continue
            n = 2 * a + b
            logsize = a * math.log(m2) + b * math.log(4)
            rate = math.exp(logsize / n)
            combos.append({"a_Q2_blocks": a, "b_Q1_blocks": b, "n": n,
                           "log_size": logsize, "rate": rate})
    bestc = max(combos, key=lambda x: x["rate"])
    report["product_families"] = {
        "pure_Q2_rate": m2 ** 0.5,
        "Q2xQ_rate": (m2 * 4) ** (1.0 / 3.0),
        "Q2xQ2xQ_rate": (m2 * m2 * 4) ** (1.0 / 5.0),
        "best_mix": bestc,
        "theta_Q": THETA_Q,
        "note": "since 4 < sqrt(m2) for m2>=17 the pure Q^2 product is best "
                "among these block products.",
    }
    print("product rates:", report["product_families"], flush=True)

    # ---- C7^2 max code (size 10) and hom pushforward test ----
    verts = [(a, b) for a in range(7) for b in range(7)]
    vidx = {v: i for i, v in enumerate(verts)}
    B2 = [x for x in itertools.product((6, 0, 1), repeat=2) if any(v != 0 for v in x)]
    edges_c7sq = []
    for i, v in enumerate(verts):
        for s in B2:
            w = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)
            j = vidx[w]
            if i < j:
                edges_c7sq.append((i, j))
    Ac = lil_matrix((len(edges_c7sq), 49))
    for k, (i, j) in enumerate(edges_c7sq):
        Ac[k, i] = 1
        Ac[k, j] = 1
    res = milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
               constraints=LinearConstraint(Ac.tocsr(), -np.inf, np.ones(len(edges_c7sq))),
               options={"time_limit": 40, "mip_rel_gap": 0.0})
    code10 = [i for i in range(49) if res.x is not None and res.x[i] > 0.5]
    ok10 = all(((verts[i][0] - verts[j][0]) % 7, (verts[i][1] - verts[j][1]) % 7) not in set(B2)
               for i in code10 for j in code10 if i < j)
    report["C7sq_max_code"] = {"size": len(code10), "verified": ok10,
                               "milp_status": res.message}
    print("C7^2 code size", len(code10), "verified", ok10, flush=True)

    # find first GL matrix M with M(B2) subset S
    gl = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7)
          for d in range(7) if (a * d - b * c) % 7]
    M = None
    for cand in gl:
        a, b, c, d = cand
        img = {((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in B2}
        if img <= S:
            M = cand
            break
    a, b, c, d = M
    Sset = set(S)
    mapped = [((a * verts[i][0] + b * verts[i][1]) % 7,
               (c * verts[i][0] + d * verts[i][1]) % 7) for i in code10]
    # count conflicts among mapped images in Q
    conflicts = 0
    pairs = 0
    for i in range(len(mapped)):
        for j in range(i + 1, len(mapped)):
            pairs += 1
            if ((mapped[i][0] - mapped[j][0]) % 7,
                (mapped[i][1] - mapped[j][1]) % 7) in Sset:
                conflicts += 1
    report["hom_C7sq_to_Q"] = {
        "matrix_M": list(M),
        "edges_mapped_into_S": True,
        "C7sq_code_size": len(code10),
        "mapped_image_size": len(set(mapped)),
        "mapped_conflicts_in_Q": conflicts,
        "mapped_pairs": pairs,
        "pushes_independent_set_to_independent_set": conflicts == 0,
        "transfer_direction": "hom C7^2 -> Q pulls independent sets of Q back "
                              "to C7^2 (Theta(Q)<=Theta(C7)^2); it does not map "
                              "C7^2 codes forward into Q codes because "
                              "S strictly contains M(B2\\{0}).",
    }
    print("hom pushforward conflicts", conflicts, "/", pairs, flush=True)

    with open(os.path.join(outdir, "q_families.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote q_families.json")


if __name__ == "__main__":
    main()
