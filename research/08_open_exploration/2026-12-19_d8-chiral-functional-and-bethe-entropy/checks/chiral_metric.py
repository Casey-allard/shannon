#!/usr/bin/env python3
"""Exact up/down chiral concentration of a {0,1} packing on C7^d.

For every full-support unsigned Fourier profile (all |k_j| in {1,2,3}; 2^d
frequencies, equivalently 2^{d-1} sign-pair classes), compute
(max |f_hat(k)|^2) / (mean |f_hat(k)|^2), then average over profiles weighted
by profile total power.  This reproduces the quoted 5.43/8.44/7.49/13.77.
"""
import sys,json
from pathlib import Path
import numpy as np

def metric(d,path):
    p=np.array([[int(x) for x in l.split()] for l in Path(path).read_text().splitlines() if l.strip()],dtype=np.int16)
    N=7**d; f=np.zeros((7,)*d); f[tuple(p.T)]=1.0
    power=np.abs(np.fft.fftn(f).reshape(-1))**2
    coords=np.array(np.unravel_index(np.arange(N),(7,)*d),dtype=np.int16).T
    ab=np.minimum(coords,7-coords); u,inv=np.unique(ab,axis=0,return_inverse=True)
    vals=[]; wts=[]
    for gi,prof in enumerate(u):
        if np.any(prof==0): continue
        pi=power[inv==gi]; vals.append(float(pi.max()/pi.mean())); wts.append(float(pi.sum()))
    vals=np.array(vals); wts=np.array(wts)
    return {'d':d,'M':len(p),'n_profiles':len(vals),'weighted_ratio':float(np.sum(vals*wts)/np.sum(wts)),'unweighted_ratio':float(vals.mean())}
if __name__=='__main__':
    print(json.dumps(metric(int(sys.argv[1]),sys.argv[2])));
