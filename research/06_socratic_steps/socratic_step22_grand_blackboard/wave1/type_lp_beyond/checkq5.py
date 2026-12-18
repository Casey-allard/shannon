#!/usr/bin/env python3
import numpy as np, math, sys
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
from qpsi_lib import build_K, types, edge_mask
for d in [1,2]:
    kd=build_K(d,q=5,exact=False); ty=kd['types']; K=kd['K']; N=kd['N']
    print('d',d,'types',ty)
    print('N',N)
    # true orbit sizes
    from math import factorial
    def multi(d,t):
        r=factorial(d)
        for x in t: r//=factorial(x)
        return r
    Ntrue=np.array([multi(d,t)*2**sum(t[1:]) for t in ty])
    print('Ntrue',Ntrue)
    sym=(K*N[None,:]-(K*N[None,:]).T)
    print('sym err with N', np.abs(sym).max())
    print('sym err with Ntrue', np.abs(K*Ntrue[None,:]-(K*Ntrue[None,:]).T).max())
    print('sum K',K.sum(axis=0))
