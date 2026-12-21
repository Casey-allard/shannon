#!/usr/bin/env python3
"""Audit a claimed generic/open D4-dominance certificate for C7-fitting tensors.

Given T (dict or dense 7x7x7), maps A,B,C (4x7 each) with (A x B x C)T = D4:
  - verify the exact restriction;
  - compute rank over F_p of the Jacobian wrt MAPS ONLY (64 x 84);
    rank 64 <=> submersion <=> IFT gives: for every small perturbation dT in
    the T-subspace there exist small dA,dB,dC with F(T+dT,m+dm)=0 -> open
    neighbourhood of T entirely inside {Q>=4}. This is what "generic/open"
    dominance needs.
  - compute rank of the FULL Jacobian [dT columns | map columns] (64 x (nsup+84)).
    Full rank 64 alone does NOT imply an open set of T: if rank(maps)=r<64, the
    liftable dT form only a codimension (64-r) subspace of the fitting subspace.
  - compute the dimension of liftable dT directions = nsup - (64-r) when rank full
    is 64 (if rank full <64, no conclusion / singular).
All arithmetic exact mod p; rank over Q >= rank mod p.
"""
import sys, os, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

P = 1000003
N = 7

def ranks_mod(M, p=P):
    import numpy as np
    A = np.array(M, dtype=object)
    # convert Fractions/int mod p
    B = np.zeros(A.shape, dtype=np.int64)
    for idx in np.ndindex(A.shape):
        v = A[idx]
        if hasattr(v, 'numerator'):
            B[idx] = (int(v.numerator) % p) * pow(int(v.denominator) % p, p-2, p) % p
        else:
            B[idx] = int(v) % p
    rows, cols = B.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if B[i, c] % p:
                piv = i; break
        if piv is None: continue
        B[[r, piv]] = B[[piv, r]]
        inv = pow(int(B[r, c]) % p, p-2, p)
        B[r] = (B[r] * inv) % p
        for i in range(rows):
            if i != r and B[i, c] % p:
                f = int(B[i, c])
                B[i] = (B[i] - f * B[r]) % p
        r += 1
        if r == rows: break
    return r

def vec(R):
    import numpy as np
    return [int(R[i][j][k]) for i in range(4) for j in range(4) for k in range(4)]

def contract(A,B,C,T):
    import numpy as np
    Tn = np.zeros((N,N,N), dtype=object)
    for (i,j,k),v in T.items():
        if v != 0: Tn[i,j,k] = v
    # convert to int if possible for speed
    R = np.zeros((4,4,4), dtype=object)
    for a,b,c in itertools.product(range(N), repeat=3):
        v = Tn[a,b,c]
        if v == 0: continue
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    if A[i][a] and B[j][b] and C[k][c]:
                        R[i,j,k] += v * int(A[i][a]) * int(B[j][b]) * int(C[k][c])
    return R

def audit(T, A, B, C, support_pred=None, p=P):
    import numpy as np
    R = contract(A,B,C,T)
    diag = [R[i][i][i] for i in range(4)]
    off = sum(1 for i,j,k in itertools.product(range(4),repeat=3) if not(i==j==k) and R[i,j,k] != 0)
    # build map Jacobian by finite differences with exact linearity: use basis derivatives
    # d/dA[row,aa]: R[i,j,k] += delta_{i,row} * sum_{b,c} B[j,b] C[k,c] T[aa,b,c]
    import itertools as it
    # Tget as dict
    def Tget(a,b,c): return T.get((a,b,c), 0) if isinstance(T, dict) else T[a,b,c]
    mapcols = []
    for which in range(3):
        for row in range(4):
            for aa in range(N):
                # compute nonzero entries of derivative
                col = {}
                # iterate nonzero T entries only
                for (a,b,c), v in (T.items() if isinstance(T,dict) else []):
                    if v == 0: continue
                    if which == 0:
                        if a != aa: continue
                        for j in range(4):
                            for k in range(4):
                                w = int(B[j][b]) * int(C[k][c]) * v
                                if w: col[(row*16+j*4+k)] = col.get((row*16+j*4+k),0)+w
                    elif which == 1:
                        if b != aa: continue
                        for i in range(4):
                            for k in range(4):
                                w = int(A[i][a]) * int(C[k][c]) * v
                                if w: col[(i*16+row*4+k)] = col.get((i*16+row*4+k),0)+w
                    else:
                        if c != aa: continue
                        for i in range(4):
                            for j in range(4):
                                w = int(A[i][a]) * int(B[j][b]) * v
                                if w: col[(i*16+j*4+row)] = col.get((i*16+j*4+row),0)+w
                mapcols.append(col)
    Mmap = [[c.get(i,0) for c in mapcols] for i in range(64)]
    rk_map = ranks_mod(Mmap, p)
    # T directions (only needed if support_pred given)
    rk_full = None; nsup = None; lift_dim = None
    if support_pred is not None:
        sup = [t for t in it.product(range(N), repeat=3) if support_pred(t)]
        nsup = len(sup)
        # derivative wrt T[tuple]: outer product A[:,a] x B[:,b] x C[:,c]
        tcols = []
        for (a,b,c) in sup:
            col = {}
            for i in range(4):
                for j in range(4):
                    for k in range(4):
                        w = int(A[i][a]) * int(B[j][b]) * int(C[k][c])
                        if w: col[(i*16+j*4+k)] = w
            tcols.append(col)
        Mfull = [[(tcols[c].get(i,0) if c < nsup else mapcols[c-nsup].get(i,0)) for c in range(nsup+84)] for i in range(64)]
        rk_full = ranks_mod(Mfull, p)
        if rk_full == 64 and rk_map <= 64:
            lift_dim = nsup - (64 - rk_map)
    return {"restriction_D4_exact": (diag == [1,1,1,1] and off == 0), "diag": [str(x) for x in diag],
            "offdiag_nonzero": off, "rank_maps_only": rk_map, "rank_full": rk_full,
            "nsup": nsup, "liftable_T_dim": lift_dim,
            "open_dominance_from_IFT": bool(rk_map == 64 and diag == [1,1,1,1] and off == 0),
            "note": "open dominance in T-subspace requires rank_maps_only==64; full-rank alone is insufficient"}

if __name__ == "__main__":
    # self-test at T_cover with w4's M (A=B=C=M, M v_i = 2e_i -> M^3 T_cover=8D4)
    Tcov = {}
    for Cset in ([0,1],[2,3],[4,5],[6]):
        v = [1 if x in Cset else 0 for x in range(7)]
        for i,j,k in itertools.product(range(7),repeat=3):
            if v[i] and v[j] and v[k]: Tcov[(i,j,k)] = Tcov.get((i,j,k),0)+1
    M = [[0]*7 for _ in range(4)]
    M[0][0]=M[0][1]=1; M[1][2]=M[1][3]=1; M[2][4]=M[2][5]=1; M[3][6]=2
    # scale Tcov by 1/8 to make D4
    Tsc = {k: __import__('fractions').Fraction(v,8) for k,v in Tcov.items()}
    def K3(t):
        def cl(u,v): return u==v or (u-v)%7 in (1,6)
        return cl(t[0],t[1]) and cl(t[0],t[2]) and cl(t[1],t[2])
    def F77(t):
        def cl(u,v): return u==v or (u-v)%7 in (1,6)
        return cl(t[0],t[1]) and (cl(t[0],t[2]) or cl(t[1],t[2]))
    print("T_cover K3:", audit(Tsc,M,M,M,K3))
    print("T_cover F77:", audit(Tsc,M,M,M,F77))
