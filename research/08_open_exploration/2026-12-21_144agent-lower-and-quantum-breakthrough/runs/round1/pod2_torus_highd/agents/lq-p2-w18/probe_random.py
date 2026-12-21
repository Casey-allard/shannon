#!/usr/bin/env python3
"""Probe: random k-dim H in F7^11; H∩B={0} rate, |F|, greedy independent set, Hoffman."""
import sys, time, json
import numpy as np
import qcore as Q

def check_H_valid(H, Bset_enc=None):
    """H rows k x 11. Return (valid, n_hit) where hit counts nonzero combos in B."""
    k = H.shape[0]
    coeffs = np.array(list(__import__('itertools').product(range(7), repeat=k)), dtype=np.int64)
    elems = (coeffs @ H) % 7
    # nonzero rows
    nz = np.nonzero(elems.any(axis=1))[0]
    E = elems[nz]
    inB = np.isin(E, [0, 1, 6]).all(axis=1)
    return (not inB.any()), int(inB.sum())

def probe(k, n_trials, seed, do_hoffman=False, do_greedy=True):
    rng = np.random.default_rng(seed)
    B = Q.gen_B()
    m = 11 - k
    out = []
    for t in range(n_trials):
        H = rng.integers(0, 7, size=(k, 11), dtype=np.int64)
        if Q.f7_rank(H) != k:
            continue
        valid, nhit = check_H_valid(H)
        if not valid:
            continue
        R, piv = Q.rref_f7(H)
        Qm, free = Q.quotient_matrix(R, piv)
        t0 = time.time()
        Fc, Fenc = Q.image_F(Qm, B)
        tF = time.time() - t0
        rec = {"k": k, "trial": t, "F_size": int(len(Fenc)), "tF": round(tF, 3)}
        if do_greedy:
            t0 = time.time()
            S, avail = Q.greedy_independent(Fc, m, rng)
            rec["greedy"] = int(len(S))
            rec["tg"] = round(time.time() - t0, 2)
            rec["M"] = int(len(S) * (7 ** k))
        out.append(rec)
        print(json.dumps(rec), flush=True)
    return out

if __name__ == "__main__":
    k = int(sys.argv[1]); nt = int(sys.argv[2]); seed = int(sys.argv[3])
    doh = len(sys.argv) > 4 and sys.argv[4] == "hoffman"
    probe(k, nt, seed, do_hoffman=doh)
