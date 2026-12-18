#!/usr/bin/env python3
import json, math
import numpy as np
THETA=3.3176672073940954
def cls(v): return min(v%7, (-v)%7)
def stats(S,d):
    n=7**d; f=np.zeros(n)
    for w in S: f[sum(int(w[i])*7**i for i in range(d))]=1.0
    F=np.fft.fftn(f.reshape([7]*d)).ravel(); P=np.abs(F)**2
    M=len(S); p=P/(n*M)
    # hhat product: 1D hhat values
    u=1.0/(2*math.cos(math.pi/7))  # c
    hh1=[1+2*u*math.cos(2*math.pi*k/7) for k in range(7)]
    # build hhat per freq idx
    hh=np.ones(n)
    for idx in range(n):
        z=idx; v=1.0
        for _ in range(d):
            v*=hh1[z%7]; z//=7
        hh[idx]=v
    is_null=np.zeros(n,dtype=bool)
    for idx in range(n):
        z=idx
        for _ in range(d):
            if cls(z%7)==3: is_null[idx]=True; break
            z//=7
    return M, float(p[~is_null].sum()), float(p[is_null].sum()), float((hh*p).sum()), float(P[0]/(n*M)), float(hh[0]), float(np.abs(hh*np.sqrt(p)).max())
if __name__=='__main__':
    W2=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k2_10.json'))['words']
    W5=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json'))['words']
    print('d2', stats([tuple(w) for w in W2],2))
    print('d5', stats([tuple(w) for w in W5],5))
    S1=[(0,),(2,),(4,)]
    print('d1', stats(S1,1))
    print('threshold d1', (THETA/7), 'd5', (THETA/7)**5)