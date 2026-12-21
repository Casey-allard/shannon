#!/usr/bin/env python3
"""Exact evaluator for general integer B (7x7), det M, lattice B^{-1}Z^7.

Lattice L = B^{-1}Z^7 mod Z^7 has index M=|det B|; exact minimal cyclic sup
distance (p-space, period 1) is min_{0!=r in R} max_i min(r_i,M-r_i)/M with
R = image(C mod M) = (1/M) Lambda/Z^7, Lambda=C Z^7, C=adj(B).
Condition for torus packing: 7*max_i min(r_i,M-r_i) >= 2M for all nonzero r.
"""
import numpy as np

def row_hnf_lower(A):
    """Integer row ops: V A = L lower triangular (nonsingular). Returns L only."""
    n=len(A); m=len(A[0])
    M=[list(map(int,row)) for row in A]
    r=0
    for c in range(m):
        if r>=n: break
        # find nonzero row >=r in col c
        nz=[i for i in range(r,n) if M[i][c]!=0]
        if not nz: continue
        while len(nz)>1:
            # pick pivot with minimal abs
            p=min(nz,key=lambda i:abs(M[i][c]))
            for i in nz:
                if i==p: continue
                q=M[i][c]//M[p][c]
                M[i]=[M[i][j]-q*M[p][j] for j in range(m)]
            nz=[i for i in range(r,n) if M[i][c]!=0]
        p=nz[0]
        if p!=r: M[r],M[p]=M[p],M[r]
        if M[r][c]<0: M[r]=[-x for x in M[r]]
        r+=1
    # now M is row echelon; for lower triangular we want L = M (rows have zeros in cols < pivot)
    return np.array(M,dtype=object)

def hnf_reps_B(B):
    """Return diagonal d (length 7) of lower-triangular H=B*U, Z^7/HZ^7 reps {a:0<=a_j<d_j}."""
    A=B.T  # V B^T = L  =>  B V^T = L^T (upper).  We need lower triangular form for reps.
    # Instead compute row hnf of B itself: row ops mix rows (not columns) - not what we want.
    # Use column HNF: B U = H lower triangular.  We can get it by applying row-HNF to A=B^T
    # and reading L: L = V B^T  =>  L^T = B V^T.  L^T is UPPER triangular.
    # For UPPER triangular H with columns h_j zero below row j, reps are not coordinatewise;
    # do HNF on B^T but for the quotient Z^7/B Z^7 use row-style: rows of L span columns of B^T.
    # Cleanest: quotient by ROWS of B^T = columns of B.  Row HNF lower L = V B^T has rows
    # l_i (i=1..7); Z^7 / (row space) has reps; and row space of B^T = column space of B.
    # The standard reps for lower-triangular row basis: {a e_j?}.  Easier: use column ops.
    return A

def col_hnf_lower(B):
    """Return H (lower triangular, integer) with H = B*U for unimodular U.
    Algorithm: apply row-HNF to B^T giving L = V B^T lower triangular?  Row-HNF gives
    UPPER triangular row echelon, so L^T = B V^T.  To get lower triangular do row-HNF on
    reversed B^T?  Instead directly: take row-HNF of P B^T P with reversal permutation P;
    then conjugate back."""
    n=B.shape[0]
    P=np.fliplr(np.eye(n,dtype=object))
    A=P @ B.T.astype(object) @ P
    L=row_hnf_lower(A)          # V A = L upper triangular in the reversed basis
    H=P @ L.T @ P               # = B * (something unimodular)?? check below
    return H

def exact_det_int(B):
    import math
    return int(round(np.linalg.det(np.asarray(B,dtype=float))))

def eval_B(B):
    """Return dict(M, rmin_scaled=7*mincyc/M, mincyc, t, ok, C_valid)."""
    B=np.asarray(B,dtype=np.int64)
    d=round(float(np.linalg.det(B)))
    if d==0: return None
    M=abs(d)
    C=np.rint(d*np.linalg.inv(B.astype(float))).astype(np.int64)
    if not np.array_equal(B@C, d*np.eye(7,dtype=np.int64)):
        # fallback exact adjugate via fractions omitted; flag
        return {'error':'adjugate mismatch','M':M}
    if d<0: C=-C
    # Column HNF: get unimodular transform via column operations directly using row_hnf on ... 
    # We will enumerate R by BFS-free method: use row HNF of C? R = C Z^7 mod M.
    # Use Smith-like: compute H = column HNF of B (B U = H lower triangular) via col_hnf_lower.
    return {'M':M,'C':C}

# -------- simpler: enumerate R via HNF of B using a direct column HNF on B.T rows --------
def col_hnf_lower_simple(B):
    """Column HNF lower triangular: return H with H = B U, U unimodular.
    Use transpose trick carefully: row-HNF of A gives upper triangular R = V A.
    Let A = P B^T P (P reversal). Row-HNF gives R = V P B^T P (R upper triangular).
    Then P R^T P = P (P^T B V^T) P?  (P R^T P) = P (P^T B V^T) P = B V^T P.
    Wait R^T = P B V^T?  R=V P B^T P => R^T = P B P V^T => P R^T P = B P V^T.
    Row ops on R (upper triangular) preserve upper triangular; R^T lower. P R^T P is
    B times unimodular (P V^T) and lower triangular? P R^T P flips both axes of a lower
    triangular matrix -> lower triangular? R upper => R^T lower => P R^T P upper? Let's test.
    """
    n=B.shape[0]
    P=np.fliplr(np.eye(n,dtype=object))
    A=P @ B.T.astype(object) @ P
    R=row_hnf_lower(A)
    H=P @ R.T @ P
    return H

if __name__=='__main__':
    import json,time
    # test on the prior bragg det4029 Toeplitz B and a random 3I+S
    Bs=[]
    sub=[1,0,0,0,0,0]; sup=[-1,0,-1,-1,-1,-1]
    B=3*np.eye(7,dtype=np.int64)
    for k in range(6):
        for i in range(6-k):
            B[i+k+1,i]=sub[k]; B[i,i+k+1]=sup[k]
    Bs.append(B)
    rng=np.random.default_rng(0)
    B=3*np.eye(7,dtype=np.int64)+rng.integers(-1,2,size=(7,7)); Bs.append(B)
    for B in Bs:
        d=round(float(np.linalg.det(B)))
        print('det',d)
        H=col_hnf_lower_simple(B)
        # verify H = B * U for some unimodular U: check H lower triangular, det same, and B^{-1}H integer
        print('H lower triangular?', all(H[i,j]==0 for i in range(7) for j in range(i+1,7)), 'Hdiag',[int(H[i,i]) for i in range(7)])
        # check H Z^7 subset B Z^7: solve U = B^{-1} H
        U=np.rint(np.linalg.inv(B.astype(float))@np.asarray(H,dtype=float)).astype(np.int64)
        print('  U int?',np.array_equal(B@U,np.asarray(H,dtype=np.int64)),'det U',round(float(np.linalg.det(U))))
        # reps: a_j in [0,d_j): z=sum a_j e_j ; R = C z mod M
        M=abs(d); C=np.rint(d*np.linalg.inv(B.astype(float))).astype(np.int64)
        if d<0: C=-C
        diag=[int(H[i,i]) for i in range(7)]
        # generate all reps by broadcasting
        arr=np.zeros((1,7),dtype=np.int64)
        for j in range(7):
            t=np.arange(diag[j],dtype=np.int64)[:,None]
            arr=(arr[:,None,:]+t[:,None]*C[:,j][None,None,:])%M
            arr=arr.reshape(-1,7)
        arr=np.unique(arr,axis=0)
        cyc=np.minimum(arr,M-arr); mx=cyc.max(axis=1); mx[0]=M
        print('  |R|',len(arr),'M',M,'mincyc',int(mx.min()),'rmin7',7*int(mx.min())/M)
