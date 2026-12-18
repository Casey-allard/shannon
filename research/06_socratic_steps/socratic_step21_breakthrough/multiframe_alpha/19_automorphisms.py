#!/usr/bin/env python3
"""Check for translation/affine symmetries of U_lowe_K6."""
import numpy as np, itertools, json
from collections import defaultdict
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
deg=A.sum(1); S={tuple(r) for r in P.tolist()}
# translation t: S+t == S. candidate t from pairs with same degree (any t = w-v)
cand=set()
bydeg=defaultdict(list)
for i,d in enumerate(deg): bydeg[int(d)].append(i)
for d,lst in bydeg.items():
    for i in lst[:20]:
        for j in lst:
            cand.add(tuple((P[j]-P[i])%7))
print('cand translations',len(cand))
auts=[]
for t in cand:
    if all(tuple((r[k]+t[k])%7 for k in range(5)) in S for r in S): auts.append(t)
print('translation auts',len(auts), auts[:5])
# check signed permutation part: for each candidate sign/perm (5!*2^5=3840), test whether maps S to S up to translation
found=[]
L=list(S)
for perm in itertools.permutations(range(5)):
    for sg in itertools.product([1,-1],repeat=5):
        Q=np.stack([sg[k]*P[:,perm[k]] for k in range(5)],axis=1)%7
        Qs={tuple(r) for r in Q.tolist()}
        # test via candidate translations
        for t in auts:
            if all(tuple((r[k]+t[k])%7 for k in range(5)) in S for r in Qs): found.append((perm,sg,t)); break
print('affine automorphisms found',len(found), found[:3])