#!/usr/bin/env python3
"""Joint BPZ realisation strike (for opus-lb-architect #187): letters {B,N,A,D,H,V} (O = empty) realised in C_7^5.
Realisation = MWIS in C_7^5 [x] Gamma_sep, Gamma_sep = Letter.sep graph + loops: (x,a)~(x',b) iff x~=x' and (a==b or sep(a,b)).
Linear weights = BPZ-rate gradient at baseR5; final states scored with the exact eval_bpz_tower_rate.
  realize_prob.py build <out.bin> [wB wN wA wD wH wV]
  realize_prob.py score <dump_all.bin> <R>
"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from c7lib import *
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
D5 = json.load(open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"))
LET = ["B", "N", "A", "D", "H", "V"]
SEP = {("B", "H"), ("B", "V"), ("N", "A"), ("N", "D"), ("N", "H"), ("N", "V"), ("A", "D"), ("A", "H"), ("D", "V")}


def sep(a, b):
    return (a, b) in SEP or (b, a) in SEP


def base_sets():
    return {"B": D5["tB5"], "N": D5["tX05"], "A": D5["tXV5"], "D": D5["tXH5"], "H": D5["tPH5"], "V": D5["tPV5"]}


def check_and_rate(sets):
    from calibrate_and_verify import eval_bpz_tower_rate
    marks = {}
    for a in LET:
        P = np.asarray(sets[a], dtype=np.int64)
        if len(P) and not is_indep(P):
            return None, f"{a} not independent"
        m = np.zeros(N5, bool)
        if len(P): m[closed_nbhd_ids(P).ravel()] = True
        marks[a] = m
    for a in LET:
        for b in LET:
            if a < b and sep(a, b) and len(sets[b]) and marks[a][np.asarray(sets[b])].any():
                return None, f"{a},{b} not separated"
    w5 = {a: len(sets[a]) for a in LET}; w5["O"] = 0
    return eval_bpz_tower_rate(w5), w5


def build(out, *w):
    w = [int(x) for x in w] if w else [1290, 480, 460, 460, 800, 800]
    nb = closed_nbhd_ids(np.arange(N5))
    rp = np.arange(0, N5 * 243 + 1, 243, dtype=np.int32)
    ci = np.sort(nb, axis=1).astype(np.int32).ravel()
    n2 = len(LET)
    N2 = np.zeros((n2, 1), dtype=np.uint64)
    for i, a in enumerate(LET):
        for j, b in enumerate(LET):
            if i == j or sep(a, b):
                N2[i, 0] |= np.uint64(1) << np.uint64(j)
    S = base_sets()
    print("seed check/rate:", check_and_rate(S))
    Z = np.zeros((N5, 1), dtype=np.uint64)
    for i, a in enumerate(LET):
        for x in S[a]:
            Z[x, 0] |= np.uint64(1) << np.uint64(i)
    with open(out, "wb") as f:
        np.array([N5, n2, 1, 1, 1], dtype=np.int32).tofile(f)
        rp.tofile(f); ci.tofile(f); N2.tofile(f); np.array(w, dtype=np.int32).tofile(f); Z.tofile(f)
    print("realize prob", out, "weights", dict(zip(LET, w)))


def score(dump, R):
    R = int(R)
    Zall = np.fromfile(dump, dtype=np.uint64).reshape(R, N5)
    res = []
    for r in range(R):
        z = Zall[r]
        sets = {a: np.where((z >> np.uint64(i)) & np.uint64(1))[0] for i, a in enumerate(LET)}
        rate, w5 = check_and_rate(sets)
        res.append((rate[0] if rate else -1, r, w5, rate[1] if rate else w5))
    res.sort(key=lambda t: -t[0])
    for t in res[:8]:
        print(json.dumps({"rate": t[0], "rep": t[1], "w5": t[2], "info": t[3]}, default=str))
    best = res[0]
    print("BEST rate %.10f vs Wave25 3.258839180620259 -> %s" % (best[0], "BEATS" if best[0] > 3.258839180620259 else "no"))
    np.save(dump + f".best_rep{best[1]}.npy", Zall[best[1]])


if __name__ == "__main__":
    {"build": build, "score": score}[sys.argv[1]](*sys.argv[2:])
