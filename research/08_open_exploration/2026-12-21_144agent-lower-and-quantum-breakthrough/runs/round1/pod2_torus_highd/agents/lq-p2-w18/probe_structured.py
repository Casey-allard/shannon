#!/usr/bin/env python3
"""Probe structured H: block lines (2,1)-type, compute validity, |F|, greedy."""
import itertools, json, time
import numpy as np
import qcore as Q

B = Q.gen_B()

def H_elems(H):
    k = H.shape[0]
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    return (coeffs @ H) % 7

def analyze(H, tag, do_greedy=True, rng=None, check=True):
    k = H.shape[0]
    m = 11 - k
    E = H_elems(H)[1:]  # nonzero
    inB = np.isin(E, [0, 1, 6]).all(axis=1)
    valid = not bool(inB.any())
    rec = {"tag": tag, "k": k, "H": H.tolist(), "valid": valid, "nH_in_B": int(inB.sum())}
    if not valid:
        return rec
    R, piv = Q.rref_f7(H)
    Qm, free = Q.quotient_matrix(R, piv)
    Fc, Fenc = Q.image_F(Qm, B)
    rec["F_size"] = int(len(Fenc))
    rec["fold_ratio"] = round(3 ** 11 / len(Fenc), 3)
    if do_greedy:
        if rng is None:
            rng = np.random.default_rng(0)
        S, avail = Q.greedy_independent(Fc, m, rng)
        rec["greedy"] = int(len(S))
        rec["M"] = int(len(S) * 7 ** k)
    return rec, Qm, Fc, Fenc, m

# block (2,1) on disjoint coordinate pairs: k blocks use 2k coords
def block_H(k, pairs=None):
    if pairs is None:
        pairs = [(2*i, 2*i+1) for i in range(k)]
    H = np.zeros((k, 11), dtype=np.int64)
    for i, (a, b) in enumerate(pairs):
        H[i, a] = 2
        H[i, b] = 1
    return H

if __name__ == "__main__":
    rng = np.random.default_rng(7)
    for k in [4, 3, 2]:
        H = block_H(k)
        res = analyze(H, f"block21_k{k}", rng=rng)
        rec = res[0]
        print(json.dumps(rec), flush=True)
