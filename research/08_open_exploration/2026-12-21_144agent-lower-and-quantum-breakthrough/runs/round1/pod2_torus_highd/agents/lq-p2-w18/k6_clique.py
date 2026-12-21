#!/usr/bin/env python3
"""Search for independent set of size 4 in k=6 quotient G=F7^5, F=pi(B)."""
import json, itertools, time
import numpy as np
import qcore as Q

vs = [4677, 3806, 6337, 5282, 13621, 1475, 358, 3511, 5966, 15429, 10873]

def decode_to_coords(vals, n):
    vals = np.asarray(vals, dtype=np.int64)
    out = np.zeros((len(vals), n), dtype=np.int64)
    for j in range(n):
        out[:, j] = vals % 7
        vals = vals // 7
    return out

def encode_coords(C, n):
    POW = (7 ** np.arange(n, dtype=np.int64))
    return (C.astype(np.int64) @ POW)

if __name__ == "__main__":
    n = 5
    cols = decode_to_coords(vs, n)          # 11 x 5
    P = cols.T.copy().astype(np.int64)      # 5 x 11
    assert Q.f7_rank(P) == 5
    B = Q.gen_B()
    Fc, Fenc = Q.image_F(P, B)
    nG = 7 ** n
    inF = np.zeros(nG, dtype=bool); inF[Fenc] = True
    Aenc = np.nonzero(~inF)[0]              # allowed differences (includes 0)
    print("|F|=", len(Fenc), "|A|=", len(Aenc), "0 in A:", 0 in Aenc)
    Aenc_nz = Aenc[Aenc != 0]
    Ac = decode_to_coords(Aenc_nz, n)       # coords of allowed nonzero diffs
    na = len(Aenc_nz)
    print("na=", na)
    # allowed(x) = True iff enc(x) in complement
    def enc_coords(C):
        return encode_coords(C, n)
    # precompute for each a in A, mask over A of (a-b) allowed
    # M[a_idx, b_idx] = allowed diff a-b
    M = np.zeros((na, na), dtype=bool)
    for i in range(na):
        dif = (Ac[i] - Ac) % 7
        enc = enc_coords(dif)
        M[i] = ~inF[enc]
    # find triples a,b,c all pairwise M
    sols = []
    t0 = time.time()
    for i in range(na):
        bi = np.nonzero(M[i])[0]
        for j in bi:
            if j <= i:
                continue
            cj = np.nonzero(M[i] & M[j])[0]
            for k in cj:
                if k <= j:
                    continue
                sols.append((int(Aenc_nz[i]), int(Aenc_nz[j]), int(Aenc_nz[k])))
    print("num 4-cliques (unordered triples) =", len(sols), "time", round(time.time()-t0,2))
    for s in sols[:20]:
        print("triple:", s, "coords:", decode_to_coords(list(s), n).tolist())
    out = {"P": P.tolist(), "vs": vs, "F_size": int(len(Fenc)),
           "A_size": int(len(Aenc)), "A_nz_enc": Aenc_nz.tolist(),
           "num_4cliques": len(sols), "triples": [list(map(int, s)) for s in sols[:200]]}
    with open("k6_cliques.json", "w") as f:
        json.dump(out, f)
