#!/usr/bin/env python3
"""d=5 quotient-coset search tools (exact F7 linear algebra, greedy MIS)."""
import numpy as np, itertools

P=7
B5=np.array(list(itertools.product((0,1,6),repeat=5)),dtype=np.int64)  # {-1,0,1}^5 mod 7
B5_SET=set(map(tuple,B5.tolist()))

def inv7(a): return int(pow(int(a)%7,5,7))

def canon_vec(v):
    """projectivize nonzero vector in F7^5: first nonzero coord -> 1"""
    v=np.array(v,dtype=np.int64)%7
    nz=np.nonzero(v)[0]
    return (v*inv7(v[nz[0]]))%7

def all_lines():
    rows=[]
    for lead in range(5):
        for rest in itertools.product(range(7),repeat=4-lead):
            v=np.zeros(5,dtype=np.int64); v[lead]=1
            if 4-lead>0: v[lead+1:]=rest
            rows.append(v)
    return np.array(rows,dtype=np.int64)

def line_valid(v):
    """H=<v>, H∩B={0} iff no nonzero multiple k v in {-1,0,1}^5."""
    for k in range(1,7):
        w=(k*v)%7
        if tuple(w.tolist()) in B5_SET: return False
    return True

def rref2(u,w):
    """RREF of 2x5 matrix over F7. returns rows, pivots or None if rank<2."""
    M=np.array([u%7,w%7],dtype=np.int64)
    piv=[]; r=0
    for c in range(5):
        nz=np.nonzero(M[r:,c])[0]
        if len(nz)==0: continue
        i=r+int(nz[0])
        if i!=r: M[[r,i]]=M[[i,r]]
        M[r]=(M[r]*inv7(M[r,c]))%7
        for j in range(2):
            if j!=r and M[j,c]!=0:
                M[j]=(M[j]-M[j,c]*M[r])%7
        piv.append(c); r+=1
        if r==2: break
    if r<2: return None,None
    return M,piv

def quotient_map(basis, pivots):
    """linear projection F7^5 -> F7^k with kernel span(basis), basis in RREF.
    Returns matrix Pm (k x 5) such that q = P @ x mod 7, and function."""
    keep=[c for c in range(5) if c not in pivots]
    k=len(keep)
    Pm=np.zeros((k,5),dtype=np.int64)
    for idx,c in enumerate(keep):
        Pm[idx,c]=1
    # subtract pivot row contributions: x' = x - sum_r x_{piv_r} basis[r]; then take keep coords
    for idx,c in enumerate(keep):
        for r,pc in enumerate(pivots):
            Pm[idx,pc]=(-int(basis[r,c]))%7
    return Pm

def quotient_F(Pm):
    """F = {P(b): b in B5} minus {0}, as set of tuples of length k."""
    Q=(B5 @ Pm.T)%7
    F=set()
    for row in Q.tolist():
        t=tuple(row)
        if any(t): F.add(t)
    return sorted(F)

def encode(q):
    """tuple in F7^k -> integer index base 7"""
    x=0
    for a in q: x=x*7+int(a)
    return x

def decode(i,k):
    out=[0]*k
    for j in range(k-1,-1,-1):
        out[j]=i%7; i//=7
    return tuple(out)

def shift_tables(k,F):
    """For each f in F, array shift[f][v] = index(v+f mod7)."""
    N=7**k
    V=np.array([decode(i,k) for i in range(N)],dtype=np.int64)  # (N,k)
    out=[]
    for f in F:
        W=(V+np.array(f,dtype=np.int64))%7
        idx=np.zeros(N,dtype=np.int32)
        for j in range(k): idx=idx*7+W[:,j]
        out.append(idx.astype(np.int32))
    return np.array(out,dtype=np.int32), N  # (|F|,N)

def greedy_mis(shifts,N,rng,n_trials=1,order=None,weights=None):
    """Random-order greedy independent set on Cayley graph with shifts."""
    best=[]
    for _ in range(n_trials):
        if order is None:
            perm=rng.permutation(N)
        else:
            perm=order
        forbidden=np.zeros(N,dtype=bool)
        chosen=[]
        for v in perm:
            v=int(v)
            if forbidden[v]: continue
            chosen.append(v)
            forbidden[v]=True
            # mark all neighbors
            forbidden[shifts[:,v]]=True
        if len(chosen)>len(best): best=chosen
    return best
