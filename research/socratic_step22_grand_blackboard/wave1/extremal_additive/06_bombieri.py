#!/usr/bin/env python3
"""I2 first test: the multiplicity-1 Bombieri pair from the independence relation 1_S * 1_A = 0."""
import json, math
import numpy as np
import sp_common as C

OUT = C.SIT + '/06_bombieri_result.json'
THETA = 3.3176672073940954

def adjacency_dense(d):
    N = 7**d
    # index = base-7 digits; build list of vertices
    verts = [tuple((i // 7**t) % 7 for t in range(d)) for i in range(N)]
    import itertools
    A = np.zeros((N, N), dtype=np.int8)
    for i, v in enumerate(verts):
        for b in itertools.product([0,1,6], repeat=d):
            if all(x == 0 for x in b): continue
            w = tuple((v[t]+b[t]) % 7 for t in range(d))
            j = sum(w[t]*7**t for t in range(d))
            A[i, j] = 1
    return A

def main():
    out = {}
    for d in [2, 3]:
        N = 7**d
        S = C.word_indices(d); k = len(S)
        A = adjacency_dense(d)
        # eigenvalues: product (1+2cos(2pi k_i/7)) - 1
        import itertools
        ev = []
        for ks in itertools.product(range(7), repeat=d):
            lam = 1.0
            for kk in ks: lam *= 1 + 2*math.cos(2*math.pi*kk/7)
            ev.append(lam - 1)
        ev = np.array(ev)
        minabs = float(np.min(np.abs(ev)))
        # verify spectrum matches dense A (sample)
        # Build M = A[:, S]; columns A delta_s.
        M = A[:, S].astype(float)
        # check rows S of M zero
        zero_on_S = float(np.max(np.abs(M[S, :])))
        rk = np.linalg.matrix_rank(M)
        # exact-ish check via gram determinant? np rank enough with integer entries small
        rec = dict(d=d, k=k, N=N, min_abs_eigenvalue=minabs,
                   max_abs_A_on_S=zero_on_S,
                   rank_A_columns_at_S=int(rk), k_equals_rank=bool(rk == k),
                   bombieri_mult1_bound=N//2, theta_pow_d=THETA**d,
                   alpha=k, bombieri_over_alpha=(N//2)/k,
                   theta_over_alpha=(THETA**d)/k)
        # Also compute: rank of A restricted full rank
        rec['rank_A'] = int(np.linalg.matrix_rank(A.astype(float)))
        out[str(d)] = rec
        print(json.dumps(rec), flush=True)
    json.dump(out, open(OUT, 'w'), indent=1)

if __name__ == '__main__': main()
