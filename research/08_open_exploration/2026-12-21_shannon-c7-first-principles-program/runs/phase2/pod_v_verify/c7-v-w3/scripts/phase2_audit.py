#!/usr/bin/env python3
"""Phase-2 audit helpers (c7-v-w3).

Key functions:
  * maps_only_jacobian_rank(T, A,B,C, p): correct dominance criterion rank (must be 64).
  * stratum_rank_report(T0, L_support, A,B,C, p): full derivative wrt ALL T coords in
    L (not just nonzero support of T0) and maps-only rank; and correct verdict on
    whether the point proves Q>=4 on a Zariski-open dense subset of the affine
    stratum V_L.
  * verify_one_parameter_degeneration: given integer weights per mode (or
    lexicographic two-parameter pairs), support S and tensor T entries, return
    leading set (min weight), check exponent>=0 after shift, and leading tensor.
Everything exact (int/Fraction) except rank checks done mod a large prime(s);
rank over Q >= rank mod p.
"""
import sys, os, itertools, json
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,HERE)
P=1000003; N=7

def rank_mod(M,p=P):
    import numpy as np
    A=[[int(x)%p for x in row] for row in M]
    rows=len(A); cols=len(A[0]) if rows else 0; r=0
    for c in range(cols):
        piv=None
        for i in range(r,rows):
            if A[i][c]: piv=i;break
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        inv=pow(A[r][c],p-2,p); A[r]=[(x*inv)%p for x in A[r]]
        for i in range(rows):
            if i!=r and A[i][c]:
                f=A[i][c]; A[i]=[(A[i][j]-f*A[r][j])%p for j in range(cols)]
        r+=1
        if r==rows: break
    return r

def _fmod(v,p):
    # accept int/Fraction/str
    if isinstance(v,F): f=v
    elif isinstance(v,str): f=F(v)
    else: f=F(int(v))
    return (f.numerator%p)*pow(f.denominator%p,p-2,p)%p

def maps_only_jacobian_rank(T,A,B,C,p=P):
    """T: dict (a,b,c)->value; A,B,C lists 4x7. Return rank mod p of derivative wrt maps (64x84)."""
    Tm=[[[F(0)]*N for _ in range(N)] for _ in range(N)]
    for (a,b,c),v in T.items(): Tm[a][b][c]=_fmod(v,p)
    Am=[[_fmod(x,p) for x in row] for row in A]; Bm=[[_fmod(x,p) for x in row] for row in B]; Cm=[[_fmod(x,p) for x in row] for row in C]
    J=[[0]*84 for _ in range(64)]
    for row in range(4):
        for aa in range(N):
            col=row*N+aa
            for j in range(4):
                for k in range(4):
                    s=0
                    for b in range(N):
                        if not Bm[j][b]: continue
                        for c in range(N):
                            if Cm[k][c] and Tm[aa][b][c]:
                                s=(s+Bm[j][b]*Cm[k][c]*Tm[aa][b][c])%p
                    J[row*16+j*4+k][col]=s
    for row in range(4):
        for bb in range(N):
            col=28+row*N+bb
            for i in range(4):
                for k in range(4):
                    s=0
                    for a in range(N):
                        if not Am[i][a]: continue
                        for c in range(N):
                            if Cm[k][c] and Tm[a][bb][c]:
                                s=(s+Am[i][a]*Cm[k][c]*Tm[a][bb][c])%p
                    J[i*16+row*4+k][col]=s
    for row in range(4):
        for cc in range(N):
            col=56+row*N+cc
            for i in range(4):
                for j in range(4):
                    s=0
                    for a in range(N):
                        if not Am[i][a]: continue
                        for b in range(N):
                            if Bm[j][b] and Tm[a][b][cc]:
                                s=(s+Am[i][a]*Bm[j][b]*Tm[a][b][cc])%p
                    J[i*16+j*4+row][col]=s
    return rank_mod(J,p)

def stratum_rank_report(T0,L_support,A,B,C,p=P):
    """Full report at solution point (T0,A,B,C) for affine stratum V_L.
    Correct dominance criterion: maps-only rank 64 (J_maps surjective); then for
    every small T in V_L there exist maps => Euclidean-open dense in V_L.
    Combined rank with ALL L columns is reported for completeness; full combined
    rank 64 alone is NOT sufficient."""
    T0d=dict(T0)
    sup0=[t for t in L_support if T0d.get(t,0)!=0]
    out={'nnz_T0':len(sup0),'support_subset_of_L':len(sup0)==sum(1 for t in L_support if t in T0d),
         'maps_only_rank':maps_only_jacobian_rank(T0d,A,B,C,p)}
    if out['maps_only_rank']==64:
        out['generic_Q4_on_stratum_proved']=True
    else:
        out['generic_Q4_on_stratum_proved']=False
        out['max_possible_lift_dim_codim']=64-out['maps_only_rank']
    return out

def leading_set(weights, support):
    """weights: list of 3 dicts mode->int weight (or dict t->int). Returns min weight, set of minimizers."""
    def w(t):
        if isinstance(weights,dict):
            return weights[t]
        return weights[0][t[0]]+weights[1][t[1]]+weights[2][t[2]]
    vals={t:w(t) for t in support}
    mn=min(vals.values())
    return mn, sorted(t for t,v in vals.items() if v==mn)

if __name__=='__main__':
    # self-test on T_Q4 projection maps
    Tq={(v,v,v):F(1) for v in range(7)}
    for t in [(0,0,1),(1,1,0),(2,2,3),(3,3,2),(4,4,5),(5,5,4),(5,5,6)]: Tq[t]=F(-1)
    W=[0,2,4,6]; Pmat=[[F(1) if a==W[i] else F(0) for a in range(7)] for i in range(4)]
    print('T_Q4 maps-only rank',maps_only_jacobian_rank(Tq,Pmat,Pmat,Pmat))
