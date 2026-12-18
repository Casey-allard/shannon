#!/usr/bin/env python3
import json, numpy as np, itertools, math, sys
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
from qpsi_lib import build_K, pair_type_law_from_set
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
d=2
words=json.load(open(CERT+'/witness_k2_10.json'))['words']
M=len(words); N=7**d
arr=np.zeros((7,)*d)
for w in words: arr[tuple(w)]+=1
F=np.fft.fftn(arr); abs2=np.abs(F)**2
# frequencies coords in {0,1,2,5,6} = all except 3,4 (-3)
mask=np.ones((7,)*d,dtype=bool)
for ax in range(d):
    idx=np.arange(7); good=(idx!=3)&(idx!=4)
    sh=[1]*d; sh[ax]=7
    mask = mask & good.reshape(sh)
print('P_pass direct', abs2[mask].sum()/(N*M), 'sum all',abs2.sum()/(N*M))
# what about 'null' = coords all != +-3? compare p from LP
ex=build_K(d,exact=False); ty=ex['types']; Nn=ex['N']; K=ex['K']; phi=K/Nn[:,None]
ty2,a=pair_type_law_from_set(words); a=np.array(a)
m3=np.array([t[3] for t in ty])
c=np.where(m3==0,K,0.0).sum(axis=0)
print('c dot a/7^d', c@a/49)
# try other masks: m3>0
print('m3>0:', np.where(m3>0,K,0.0).sum(axis=0)@a/49)
# find types with m3>0 and X values
X=phi@a
for t,x in zip(ty,X):
    print(t, round(x,4))
