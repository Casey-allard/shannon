#!/usr/bin/env python3
import json, math, time
import numpy as np
THETA=3.3176672073940954
def cls(v): return min(v%7, (-v)%7)
def stats_words(S,d):
    n=7**d; f=np.zeros(n)
    for w in S: f[sum(int(w[i])*7**i for i in range(d))]=1.0
    F=np.fft.fftn(f.reshape([7]*d)).ravel(); P=(np.abs(F)**2).astype(np.float64)
    M=len(S); p=P/(n*M)
    isnull=np.zeros(n,dtype=bool)
    # vectorized null detection via digit decomposition
    z=np.arange(n,dtype=np.int64); hit=np.zeros(n,dtype=bool)
    for _ in range(d):
        dig=z%7; z//=7; hit |= (dig==3)|(dig==4)
    isnull=hit
    return dict(d=d,M=M,P_pass=float(p[~isnull].sum()),P_null=float(p[isnull].sum()),
                threshold=float((THETA/7)**d), ratio=float(p[~isnull].sum()/(THETA/7)**d),
                delta=float(p[~isnull].sum()-(THETA/7)**d), p0=float(p[0]))
if __name__=='__main__':
    for d,fn in [(7,'witness_k7_3686.json')]:
        J=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/'+fn))
        t0=time.time(); r=stats_words(J['words'],d); print(r, 'time %.1f'%(time.time()-t0))
        json.dump(r, open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier/w1_stats_d7.json','w'), indent=1)