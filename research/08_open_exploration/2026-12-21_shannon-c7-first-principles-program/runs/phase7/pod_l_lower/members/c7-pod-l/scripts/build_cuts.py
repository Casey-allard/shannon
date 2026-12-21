"""Shared utilities: Q, cliques, Aut(Q) perms, orbit cuts for size-22 m patterns."""
import itertools, json, os, numpy as np
from scipy.sparse import csr_matrix
P=7
def build():
    S=set()
    for x,y,z in itertools.product((-1,0,1),repeat=3):
        if (x,y,z)==(0,0,0): continue
        t=x%7; S.add(((y-t*2)%7,(z-t*3)%7))
    V=[(a,b) for a in range(7) for b in range(7)]; idx={v:i for i,v in enumerate(V)}
    adj=[0]*49
    for i,g in enumerate(V):
        for s in S:
            if s!=(0,0): adj[i]|=1<<idx[((g[0]+s[0])%7,(g[1]+s[1])%7)]
    # maximal cliques BK (pivot)
    maxc=[]
    def bk(R,Pm,X):
        if Pm==0 and X==0: maxc.append(R); return
        u=(Pm|X).bit_length()-1 if (Pm|X) else -1
        cand=Pm & ~adj[u] if u>=0 else Pm
        while cand:
            vb=cand&-cand; v=vb.bit_length()-1
            bk(R|vb,Pm&adj[v],X&adj[v]); Pm&=~vb; X|=vb; cand&=~vb
    bk(0,(1<<49)-1,0)
    cliques=[[i for i in range(49) if (c>>i)&1] for c in maxc]
    gl=[]
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7==0: continue
        if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S if (x,y)!=(0,0)): gl.append((a,b,c,d))
    perms=[]
    for A in gl:
        for t in V:
            perms.append([idx[((A[0]*V[i][0]+A[1]*V[i][1]+t[0])%7,(A[2]*V[i][0]+A[3]*V[i][1]+t[1])%7)] for i in range(49)])
    return S,V,idx,maxc,cliques,perms
def orbit_images(m,perms):
    u=[1 if x>=1 else 0 for x in m]; w=[1 if x>=2 else 0 for x in m]
    out=set()
    for p in perms:
        uu=[0]*49; ww=[0]*49
        for i in range(49):
            uu[p[i]]=u[i]; ww[p[i]]=w[i]
        out.add((tuple(uu),tuple(ww)))
    return out
def base_matrices(cliques):
    rows=[];cols=[];data=[];lb=[];ub=[];r=0
    def addrow(ent,b,lo=-np.inf):
        nonlocal r
        for c,v in ent: rows.append(r);cols.append(c);data.append(v)
        lb.append(lo);ub.append(b);r+=1
    for i in range(49): addrow([(i,-1.0),(49+i,1.0)],0.0)  # w_i - u_i <= 0
    for C in cliques: addrow([(i,1.0) for i in C]+[(49+i,1.0) for i in C],4.0)
    addrow([(i,1.0) for i in range(49)]+[(49+i,1.0) for i in range(49)],22.0,22.0)
    return csr_matrix((data,(rows,cols)),shape=(r,98)),np.array(lb),np.array(ub)
def cut_for(u,w):
    row=np.zeros(98)
    for i in range(49):
        if u[i]: row[i]=1.0
        else: row[i]=-1.0
        if w[i]: row[49+i]=1.0
        else: row[49+i]=-1.0
    return row, sum(u)+sum(w)-1.0
