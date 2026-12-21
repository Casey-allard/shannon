"""Small graph gadget composition library for p2-w05 (gadget_composition)."""
from __future__ import annotations
import numpy as np

def n(A): return int(A.shape[0])

def cycle(nn):
    A=np.zeros((nn,nn),dtype=bool)
    for i in range(nn):
        A[i,(i+1)%nn]=True; A[i,(i-1)%nn]=True
    return A

def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C

def empty(nn): return np.zeros((nn,nn),dtype=bool)

def clique(nn):
    A=np.ones((nn,nn),dtype=bool); np.fill_diagonal(A,False); return A

def path(nn):
    A=np.zeros((nn,nn),dtype=bool)
    for i in range(nn-1): A[i,i+1]=A[i+1,i]=True
    return A

def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A

def disjoint_union(A,B):
    na,nb=A.shape[0],B.shape[0]
    M=np.zeros((na+nb,na+nb),dtype=bool); M[:na,:na]=A; M[na:,na:]=B; return M

def join(A,B):
    na,nb=A.shape[0],B.shape[0]
    M=np.ones((na+nb,na+nb),dtype=bool); np.fill_diagonal(M,False)
    M[:na,:na]=A; M[na:,na:]=B; return M

def lex(A,B):
    """Lexicographic product G[H]: (g,h)~(g',h') iff g~g' or (g=g' and h~h')."""
    na,nb=A.shape[0],B.shape[0]
    M=np.zeros((na*nb,na*nb),dtype=bool)
    for g in range(na):
        for gp in range(na):
            for h in range(nb):
                for hp in range(nb):
                    if g==gp:
                        if h!=hp and B[h,hp]: M[g*nb+h,g*nb+hp]=True
                    elif A[g,gp]:
                        M[g*nb+h,gp*nb+hp]=True
    return M

def strong(A,B):
    na,nb=A.shape[0],B.shape[0]
    Aa=A|np.eye(na,dtype=bool); Bb=B|np.eye(nb,dtype=bool)
    M=np.kron(Aa,Bb); np.fill_diagonal(M,False); return M

def mycielski(A):
    """Mycielskian M(G): v_i (copy G), u_i, w; u_i~v_j iff v_i~v_j in G; w~u_i."""
    nn=A.shape[0]
    M=np.zeros((2*nn+1,2*nn+1),dtype=bool)
    M[:nn,:nn]=A
    for i in range(nn):
        for j in range(nn):
            if A[i,j]: M[nn+i,j]=M[j,nn+i]=True
    for i in range(nn):
        M[2*nn,nn+i]=M[nn+i,2*nn]=True
    return M

def cone(A): return join(A,clique(1))
def add_clique_join(A,r): return join(A,clique(r))
def add_clique_union(A,r): return disjoint_union(A,clique(r))
def add_empty_union(A,r): return disjoint_union(A,empty(r))
def blowup_clique(A,r): return lex(A,clique(r))
def blowup_empty(A,r): return lex(A,empty(r))

def edges(A): return [(i,j) for i in range(A.shape[0]) for j in range(i+1,A.shape[0]) if A[i,j]]

def is_vt(A):
    """rough vertex-transitivity check by degree sequence and common-neighbour profiles."""
    nn=A.shape[0]
    if nn==0: return True
    deg=A.sum(axis=1)
    if len(set(deg.tolist()))>1: return False
    # distance partition counts via BFS for each vertex
    sigs=set()
    for s in range(nn):
        d=np.full(nn,-1); d[s]=0; q=[s]
        for v in q:
            for u in np.where(A[v])[0]:
                if d[u]<0: d[u]=d[v]+1; q.append(u)
        sigs.add(tuple(sorted(d.tolist())))
    return len(sigs)==1
