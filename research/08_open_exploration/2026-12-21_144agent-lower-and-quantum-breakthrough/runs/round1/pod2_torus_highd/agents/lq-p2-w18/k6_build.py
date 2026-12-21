#!/usr/bin/env python3
"""k=6 quotient: H = ker(P), P 5x11 with 11 dissociated columns in F7^5.
Computes H∩B={0} check, F=pi(B), |F|, spectrum/Hoffman, greedy MIS."""
import itertools, json, time
import numpy as np
import qcore as Q

def decode_to_coords(vals, n):
    # vals list of base-7 encoded ints -> (len, n) coords
    out = np.zeros((len(vals), n), dtype=np.int64)
    for i, v in enumerate(vals):
        v = int(v)
        for j in range(n):
            out[i, j] = v % 7
            v //= 7
    return out

def P_from_columns(cols_enc, n=5):
    """cols_enc: list of encoded vectors in F7^n -> P (n x 11)"""
    C = decode_to_coords(cols_enc, n)  # 11 x n
    return C.T.copy().astype(np.int64)

def check_valid_H_via_P(P, B=None):
    """H=ker(P). valid iff no nonzero b in B with P b=0."""
    if B is None: B = Q.gen_B()
    M = (B.astype(np.int64) @ P.T) % 7
    zero = ~M.any(axis=1)
    return int(zero.sum()) == 1  # only b=0

if __name__ == "__main__":
    # found dissociated columns from probe_dissociated (n=5)
    vs = [4677, 3806, 6337, 5282, 13621, 1475, 358, 3511, 5966, 15429, 10873]
    P = P_from_columns(vs, 5)
    print("P=\n", P)
    print("rank(P)=", Q.f7_rank(P))
    B = Q.gen_B()
    print("valid_H (only zero maps to 0):", check_valid_H_via_P(P, B))
    # F image
    m = 5
    Fc, Fenc = Q.image_F(P, B)
    print("|F|=", len(Fenc), "of n=", 7**m)
    rng = np.random.default_rng(5)
    t0 = time.time()
    S, avail = Q.greedy_independent(Fc, m, rng)
    print("greedy |I|=", len(S), "M=", len(S)*7**6, "time", round(time.time()-t0,2))
    Fset = set(Fenc.tolist())
    print("exact indep:", Q.check_independent(S, Fset, m))
    from probe_spectrum import spectrum_from_Fc
    spec = spectrum_from_Fc(Fc, m)
    print("spectrum:", {k: round(v,3) for k,v in spec.items()})
    # decode S vertices to coords in G = F7^5 (these are 'r' in G)
    Sc = decode_to_coords(S.tolist(), m)
    print("S coords:\n", Sc)
    json.dump({"P": P.tolist(), "vs": vs, "F_size": int(len(Fenc)),
               "greedy_S_enc": S.tolist(), "greedy_S_coords": Sc.tolist(),
               "spec": spec}, open("k6_first.json", "w"))
