#!/usr/bin/env python3
"""Quick independent checks: n=1 u1-face vertices, n=2 random LP vertices, known90 sanity.
Full n=2/n=3 LP/Frank-Wolfe outputs were produced by the same construction saved in
outputs/u1_face_lp_vertices.txt, u1_face_lp_vertices_n2.json/n3.json, u1_face_frankwolfe.json."""
import json, math, itertools, numpy as np
from scipy.optimize import linprog
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
u1=1/(2*math.cos(math.pi/7)); rng=np.random.default_rng(20261221)
W1=np.eye(7)
for j in range(7): W1[j,(j+1)%7]=u1; W1[j,(j-1)%7]=u1
ev,V=np.linalg.eigh(W1)
# known90 sanity
p=ROOT+'/runs/phase8/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'
d=json.load(open(p)); reps=d['reps']; sizes=d['orbit_sizes']
print('known90',len(reps),'orbit_sizes_sum',sum(sizes),'all_size22_valid',all(sum(m)==22 and all(x in (0,1,2) for x in m) for m in reps))
# n=1 face: constant + two zero modes; affine dim 2
const=V[:,np.argmax(ev)]; zeros=V[:,ev<1e-9]; B=np.column_stack([const,zeros]); N=7; u=np.ones(N)/math.sqrt(N); Bp=B-np.outer(u,u@B)
A=-Bp; b=np.full(N,1/N); res=[]
for it in range(200):
 c=rng.normal(size=N); r=linprog(-(Bp.T@c),A_ub=A,b_ub=b,bounds=[(None,None)]*Bp.shape[1],method='highs')
 if r.success:
  q=1/N+Bp@r.x
  if q.min()>-1e-8 and all(np.max(np.abs(q-x[0]))>1e-9 for x in res):
   res.append((q,float(q@q),float(-np.sum(q[q>1e-14]*np.log(q[q>1e-14])))))
print('n1 vertices',len(res),'max_norm2',max(r[1] for r in res),'min_H',min(r[2] for r in res),'target_norm',7**(-2/3),'target_H',(2/3)*math.log(7))
