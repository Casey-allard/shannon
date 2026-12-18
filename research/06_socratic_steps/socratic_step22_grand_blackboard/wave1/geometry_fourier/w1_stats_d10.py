#!/usr/bin/env python3
import json, math, time, os
import numpy as np
from scipy import fft as sfft
THETA=3.3176672073940954
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
if __name__=='__main__':
    d=10; n=7**d
    J=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k10_134753_gadget.json'))
    B5=J['core_B_words5']; BD=J['boundary_words10']
    W=[list(a)+list(b) for a in B5 for b in B5]+[list(w) for w in BD]
    M=len(W)
    print('constructed M', M, 'expected', J['size'], flush=True)
    print('M',M,'n',n, flush=True)
    t0=time.time()
    f=np.zeros(n, dtype=np.float32)
    for w in W: f[sum(int(w[i])*7**i for i in range(d))]=1.0
    print('filled',time.time()-t0, flush=True)
    F=sfft.rfftn(f.reshape([7]*d), workers=8)
    print('fft done',time.time()-t0, F.dtype, F.shape, flush=True)
    P=np.abs(F).astype(np.float32)**2
    del F
    P=P.ravel()
    idx=np.arange(P.size, dtype=np.int64)
    passband=np.ones(P.size, dtype=bool)
    for k in range(d-1):
        passband &= ((idx%7)!=3)&((idx%7)!=4); idx//=7
    passband &= (idx!=3)
    Ppass=float(P[passband].sum())/(n*M)
    print('P_pass',Ppass,'threshold',(THETA/7)**d,'ratio',Ppass/(THETA/7)**d, flush=True)
    out={'d':d,'M':M,'P_pass':Ppass,'threshold':(THETA/7)**d,'ratio':Ppass/(THETA/7)**d, 'c_d':Ppass**(1.0/d)}
    json.dump(out, open(os.path.join(HERE,'w1_stats_d10.json'),'w'), indent=1)
    print('saved',out)