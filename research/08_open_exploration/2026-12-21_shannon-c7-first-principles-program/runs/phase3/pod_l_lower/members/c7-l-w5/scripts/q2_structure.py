#!/usr/bin/env python3
"""Structure of the verified large independent sets in Q^2 (size 20/21+)."""
import itertools
import json
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
B = (1, 2, 3)


def red(x):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)


def main():
    outdir = os.path.join(HERE, "..", "outputs")
    os.makedirs(outdir, exist_ok=True)
    S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    compT = {(a, b) for a in range(7) for b in range(7)} - T
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    # pick best available witness
    cand = [os.path.join(outdir, f) for f in ["q2_ils_witness.txt", "q2_milp_witness.txt"]]
    cand.append(os.path.join(HERE, "..", "..", "..", "..", "phase2", "pod_l_lower",
                             "members", "c7-l-w5", "outputs", "q2_witness.txt"))
    chosen_path = None
    best = []
    for p in cand:
        if os.path.exists(p):
            with open(p) as f:
                vals = [int(line.strip()) for line in f if line.strip()]
            if len(vals) > len(best):
                best = vals
                chosen_path = p
    def decode(k):
        return divmod(k, 49)  # (u,v) in Z7^2 x Z7^2 indices

    def conflict(a, b):
        ua, va = decode(a); ub, vb = decode(b)
        d1 = ((verts[ua][0] - verts[ub][0]) % 7, (verts[ua][1] - verts[ub][1]) % 7)
        d2 = ((verts[va][0] - verts[vb][0]) % 7, (verts[va][1] - verts[vb][1]) % 7)
        return d1 in T and d2 in T
    ok = all(not conflict(a, b) for i, a in enumerate(best) for b in best[i + 1:])
    report = {"witness_path": chosen_path, "size": len(best),
              "verified_independent": ok}
    # translate to contain 0
    u0, v0 = decode(best[0])
    g0 = verts[u0]; h0 = verts[v0]
    A = []
    for k in best:
        u, v = decode(k)
        a = verts[u]; b = verts[v]
        a2 = ((a[0] - g0[0]) % 7, (a[1] - g0[1]) % 7)
        b2 = ((b[0] - h0[0]) % 7, (b[1] - h0[1]) % 7)
        A.append(idx[a2] * 49 + idx[b2])
    A = sorted(set(A))
    report["contains_zero"] = 0 in A
    report["translated_verified"] = all(not conflict(a, b) for i, a in enumerate(A)
                                        for b in A[i + 1:])
    report["normalized_A"] = A
    # projections
    U = [decode(k)[0] for k in A]
    V = [decode(k)[1] for k in A]
    report["projection"] = {
        "first_size": len(set(U)), "second_size": len(set(V)),
        "first_fiber_hist": dict(Counter(Counter(U).values())),
        "second_fiber_hist": dict(Counter(Counter(V).values())),
        "is_product": len(set(U)) * len(set(V)) == len(A),
        "max_fiber": max(Counter(U).values()),
    }
    # translation stabilizer
    def add_group(k, t):
        # group addition in Z7^2 x Z7^2 (index representation u*49+v)
        ua, va = decode(k); ub, vb = decode(t)
        a = verts[ua]; b = verts[va]; c = verts[ub]; d = verts[vb]
        a2 = ((a[0] + c[0]) % 7, (a[1] + c[1]) % 7)
        b2 = ((b[0] + d[0]) % 7, (b[1] + d[1]) % 7)
        return idx[a2] * 49 + idx[b2]
    Aset = set(A)
    diffs = set()
    for a in A:
        for b in A:
            # a - b
            ua, va = decode(a); ub, vb = decode(b)
            a1 = verts[ua]; b1 = verts[va]; a2 = verts[ub]; b2 = verts[vb]
            d1 = ((a1[0] - a2[0]) % 7, (a1[1] - a2[1]) % 7)
            d2 = ((b1[0] - b2[0]) % 7, (b1[1] - b2[1]) % 7)
            diffs.add((d1, d2))
    stab = []
    for t in diffs:
        tt = idx[t[0]] * 49 + idx[t[1]]
        if all(add_group(a, tt) in Aset for a in A):
            stab.append(t)
    report["translation_stabilizer_order"] = len(stab)
    report["translation_stabilizer"] = sorted([list(t[0])+list(t[1]) for t in stab])
    # difference multiplicities
    cnt = Counter()
    for a in A:
        for b in A:
            ua, va = decode(a); ub, vb = decode(b)
            a1 = verts[ua]; b1 = verts[va]; a2 = verts[ub]; b2 = verts[vb]
            d1 = ((a1[0] - a2[0]) % 7, (a1[1] - a2[1]) % 7)
            d2 = ((b1[0] - b2[0]) % 7, (b1[1] - b2[1]) % 7)
            cnt[(d1, d2)] += 1
    # classify differences by membership in T
    cat = Counter()
    for (d1, d2) in diffs:
        c1 = d1 in T; c2 = d2 in T
        if d1 == (0, 0) and d2 == (0, 0):
            cat["zero"] += 1
        elif c1 and c2:
            cat["forbidden_TxT"] += 1
        elif (not c1) and (not c2):
            cat["both_outside_T"] += 1
        elif c1:
            cat["first_T_second_outside"] += 1
        else:
            cat["first_outside_second_T"] += 1
    report["differences"] = {
        "ordered_pairs": len(A) * len(A),
        "supported_differences": len(diffs),
        "multiplicity_histogram": {str(k): v for k, v in sorted(Counter(cnt.values()).items())},
        "membership_categories": dict(cat),
        "forbidden_differences_present": cat.get("forbidden_TxT", 0),
    }
    # coordinate swap symmetry
    def swap(k):
        u, v = decode(k)
        return v * 49 + u
    report["fixed_by_coordinate_swap"] = sorted(A) == sorted(swap(a) for a in A)
    with open(os.path.join(outdir, "q2_structure.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("structure size", len(A), "verified", ok,
          "proj", report["projection"]["first_size"],
          report["projection"]["second_size"],
          "stab", len(stab), "diffs", len(diffs),
          "cat", cat, flush=True)


if __name__ == "__main__":
    main()
