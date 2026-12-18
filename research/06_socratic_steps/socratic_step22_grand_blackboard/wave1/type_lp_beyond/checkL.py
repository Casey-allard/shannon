#!/usr/bin/env python3
import numpy as np, math, itertools, sys
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
from qpsi_lib import build_K
for d in [2,3]:
    ex=build_K(d,exact=False); ty=ex['types']; K=ex['K']; N=ex['N']
    allv=list(itertools.product(range(7),repeat=d))
    def tp(v):
        c=[0]*4
        for x in v: c[min(x%7,7-x%7)]+=1
        return tuple(c)
    # pick a random a vector of type m
    for mi,m in enumerate(ty[:5]):
        mv=[]
        for cl in range(1,4): mv += [cl]*m[cl]
        mv += [0]*m[0]
        L=[]
        for ti,t in enumerate(ty):
            L.append(sum(math.cos(2*math.pi*sum(a*b for a,b in zip(mv,z))/7) for z in allv if tp(z)==t))
        L=np.array(L)
        e1=np.abs(L-K[mi,:]).max(); e2=np.abs(L-K[:,mi]).max()
        print('d',d,'m',m,'err L=K[m,:]',round(e1,8),'err L=K[:,m]',round(e2,8))
