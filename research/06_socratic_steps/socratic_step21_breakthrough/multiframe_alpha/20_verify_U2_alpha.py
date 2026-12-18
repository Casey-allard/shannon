#!/usr/bin/env python3
"""Verify alpha(U_lowe_K2)=367 certificate: bipartite + perfect matching on non-isolated part, plus isolated vertices."""
import numpy as np, scipy.sparse as sp, scipy.sparse.csgraph as cg
from scipy.sparse.csgraph import maximum_bipartite_matching
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(T+'/frames/U_lowe_K2.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
deg=A.sum(1); iso=np.nonzero(deg==0)[0]; print('n',n,'isolated',len(iso),'noniso',n-len(iso))
B=A.copy(); B[iso,:]=False; B[:,iso]=False
nc,lab=cg.connected_components(sp.csr_matrix(B),directed=False)
print('components on noniso:',nc,'sizes',np.bincount(lab)[:20].tolist())
# bipartite check
col=np.full(n,-1); ok=True; import collections
for s in range(n):
    if deg[s]==0 or col[s]>=0: continue
    col[s]=0; dq=collections.deque([s])
    while dq:
        u=dq.popleft()
        for v in np.nonzero(A[u])[0]:
            if col[v]<0: col[v]=1-col[u]; dq.append(v)
            elif col[v]==col[u]: ok=False
print('bipartite:',ok)
if ok:
    L=np.nonzero(col==0)[0]; R=np.nonzero(col==1)[0]; print('parts',len(L),len(R))
    M=sp.csr_matrix(A[np.ix_(L,R)]); mm=maximum_bipartite_matching(M,perm_type='column')
    print('max matching',int((mm>=0).sum()),'of',min(len(L),len(R)))
    print('alpha = n - matching =', n-int((mm>=0).sum()))