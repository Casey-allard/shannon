#!/usr/bin/env python3
"""Odd-cycle separation on the clique-LP optimum x*: doubled-graph shortest odd cycle."""
import numpy as np, itertools, time
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.optimize import linprog
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
E=np.argwhere(np.triu(A,1))
x=np.load(R+'/results/cliquelp_K6_x.npy')
# doubled graph: node v+n*par
rows=[]; cols=[]; vals=[]
for u,v in E:
    w=1.0-x[u]-x[v]
    w=max(w,0.0)
    for a,b in [(u,v+n),(v+n,u),(v,u+n),(u+n,v)]:
        rows.append(a); cols.append(b); vals.append(w)
H=csr_matrix((vals,(rows,cols)),shape=(2*n,2*n))
t0=time.time()
dist,pred=dijkstra(H, directed=False, indices=np.arange(n), return_predecessors=True)
print('dijkstra %.1fs'%(time.time()-t0), flush=True)
d=dist[np.arange(n), np.arange(n)+n]
s=int(np.argmin(d)); print('min odd closed walk weight', d[s], 'source',s)
# reconstruct
path=[s+n]; cur=s+n
while cur!=s:
    cur=int(pred[s,cur]); path.append(cur)
    if len(path)>200: break
path=path[::-1]
cyc=[]; ok=True
for nd in path:
    v=nd%n
    if cyc and v==cyc[0]: break
    if v in cyc: ok=False; break
    cyc.append(v)
print('walk len',len(path),'cycle verts',len(cyc),'simple?',ok)
val=x[cyc].sum()-(len(cyc)-1)/2
print('violation',val)
print('path nodes',path[:20])
np.save(R+'/results/oddcycle_cand.npy', np.array(cyc,dtype=np.int64))