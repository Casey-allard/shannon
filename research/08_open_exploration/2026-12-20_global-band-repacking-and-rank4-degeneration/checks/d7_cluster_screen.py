#!/usr/bin/env python3
"""Screen d7 local neighborhood releases of 1,2,3 occupied fibers: active base-cell independent number."""
import json,numpy as np,itertools
A=json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json'))
a=np.array(A['vertices'],dtype=np.int16); S=np.zeros((7,)*7,dtype=np.uint8); S[tuple(a.T)]=1
support=sorted(set(map(tuple,a[:,:2].tolist())))
def dilate(X):
 B=X.copy()
 for ax in range(7):
  C=B.copy(); C|=np.roll(B,1,axis=ax); C|=np.roll(B,-1,axis=ax); B=C
 return B
def alpha(ids):
 def adj(a,b): return min((a[0]-b[0])%7,(b[0]-a[0])%7)<=1 and min((a[1]-b[1])%7,(b[1]-a[1])%7)<=1
 best=1
 for k in range(2,len(ids)+1):
  for comb in itertools.combinations(ids,k):
   if all(not adj(comb[i],comb[j]) for i in range(k) for j in range(i+1,k)): best=k
 return best
for r in (1,2,3,4):
 best=0; arg=None
 for ss in itertools.combinations(support,r):
  cells=set()
  for u,v in ss:
   for dx,dy in itertools.product((-1,0,1),repeat=2): cells.add(((u+dx)%7,(v+dy)%7))
  fr=S.copy(); occ=np.zeros_like(S,bool)
  for u,v in cells: fr[u,v]=0; occ[u,v]=1
  allowed=(1-dilate(fr)).astype(bool)&occ
  ids=[(u,v) for u in range(7) for v in range(7) if allowed[u,v].any()]
  al=alpha(ids)
  if al>best: best=al; arg=(ss,len(ids))
 print('r',r,'max_base_alpha',best,'<=r?',best<=r,'arg',arg)
