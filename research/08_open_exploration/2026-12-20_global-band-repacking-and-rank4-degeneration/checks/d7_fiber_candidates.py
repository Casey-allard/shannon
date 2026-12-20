#!/usr/bin/env python3
"""Candidate fibers after freeing a small 2D base-fiber neighborhood in the M=3670 seed.
Any set of allowed base cells that is a clique in C7^2 forces all selected points to have
distinct 5D coordinates (otherwise same coordinate + adjacent base => conflict), so
|S| <= alpha(C7^5)=367 in that cluster.  These local neighbor-fiber freeings cannot beat 3670.
"""
import json,numpy as np
src='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json'
a=np.array(json.load(open(src))['vertices'],dtype=np.int16); S=np.zeros((7,)*7,dtype=np.uint8); S[tuple(a.T)]=1
def dilate(A):
 B=A.copy()
 for ax in range(7):
  C=B.copy(); C|=np.roll(B,1,axis=ax); C|=np.roll(B,-1,axis=ax); B=C
 return B
center=(0,1)
clusters={'single':[center],'pair_center+(1,1)':[center,(1,1)],'cross5':[center,(6,1),(1,1),(0,0),(0,2)],'box9':[((center[0]+dx)%7,(center[1]+dy)%7) for dx in(-1,0,1) for dy in(-1,0,1)]}
for name,cells in clusters.items():
 fr=S.copy(); occ=np.zeros_like(S,bool)
 for u,v in cells: fr[u,v]=0; occ[u,v]=1
 allowed=(1-dilate(fr)).astype(bool)&occ
 counts={f'{u},{v}':int(allowed[u,v].sum()) for u,v in cells}
 active=[(int(u),int(v)) for u,v in cells if allowed[u,v].any()]
 clique=all(min((active[i][0]-active[j][0])%7,(active[j][0]-active[i][0])%7)<=1 and min((active[i][1]-active[j][1])%7,(active[j][1]-active[i][1])%7)<=1 for i in range(len(active)) for j in range(i+1,len(active)))
 print(name,'candidates',int(allowed.sum()),'active',active,'base_clique',clique,'upper<=367' if clique else '')
