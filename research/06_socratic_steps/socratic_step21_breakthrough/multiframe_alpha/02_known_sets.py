#!/usr/bin/env python3
"""Check known 367-sets inside U_lowe_K6: independence and addable vertices."""
import json, numpy as np
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
A=np.load(R+'/results/adj_K6.npy')
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64)
code={tuple(r):i for i,r in enumerate(P.tolist())}
def loadset(p):
    Q=np.loadtxt(p,dtype=np.int64)
    if Q.ndim==1: Q=Q[None,:]
    return Q
sets={'K5mis':T+'/m2/alpha_U_lowe_K5_mis.txt','I_tandon':T+'/data/I_tandon.txt','X_tandon':T+'/data/X_tandon.txt'}
for name,p in sets.items():
    Q=loadset(p); idx=[code.get(tuple(r),-1) for r in Q.tolist()]; miss=sum(1 for i in idx if i<0); idx=[i for i in idx if i>=0]
    bad=int(A[np.ix_(idx,idx)].sum()//2)
    blocked=A[idx].any(0) if idx else np.zeros(len(P),bool)
    add=int(np.sum(~blocked)-len(idx))
    # best single-swap: remove a set vertex, add 2? compute #outside with exactly 1 neighbor in S distribution
    cnt=A[:,idx].sum(1)
    from collections import Counter
    print(name, 'n',len(Q),'missing',miss,'badsets',bad,'addable',add,'cntdist',dict(Counter(cnt.tolist())))

# also check: does the K5 optimum equal any frame? overlaps
K5=np.loadtxt(T+'/m2/alpha_U_lowe_K5_mis.txt',dtype=np.int64)
I=np.loadtxt(T+'/data/I_tandon.txt',dtype=np.int64); X=np.loadtxt(T+'/data/X_tandon.txt',dtype=np.int64)
print('K5mis ∩ I', len({tuple(r) for r in K5.tolist()} & {tuple(r) for r in I.tolist()}))
print('K5mis ∩ X', len({tuple(r) for r in K5.tolist()} & {tuple(r) for r in X.tolist()}))
# components of U6
import scipy.sparse as sp, scipy.sparse.csgraph as cg
n=len(P); ncomp,lab=cg.connected_components(sp.csr_matrix(A),directed=False)
print('components',ncomp, np.bincount(lab).tolist()[:20])
print('degree hist', np.bincount(A.sum(1)).tolist())