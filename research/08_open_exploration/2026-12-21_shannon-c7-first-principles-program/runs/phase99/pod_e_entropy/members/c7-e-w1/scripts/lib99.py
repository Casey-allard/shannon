#!/usr/bin/env python3
"""Phase99 c7-e-w1 shared helpers: reuse Phase97/98 libs and spectra read-only."""
import sys, json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
MEMBER=HERE.parent
RUNS=MEMBER.parents[3]
P97=RUNS/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
if str(P97) not in sys.path: sys.path.insert(0,str(P97))
import lib96 as L
OUT=MEMBER/"outputs"; OUT.mkdir(exist_ok=True)
U=float(L.U)

def digits_all(N,d):
    x=np.arange(N,dtype=np.int64); o=np.empty((N,d),dtype=np.int64)
    for i in range(d):
        o[:,i]=x%7; x//=7
    return o

def enc(v):
    a=np.asarray(v,dtype=np.int64)%7
    if a.ndim==1: a=a[None,:]
    return int(L.L.encode_mod7(a)[0])

def code_of_vec(v):
    v=np.asarray(v,dtype=np.int64)%7
    return int(v@(7**np.arange(len(v))))

def mu_fft(K,a):
    """mu[s,c]=P(a.x=c | Kx=s) for uniform weighted ternary cube at weight U."""
    K=np.asarray(K,dtype=np.int64)%7; a=np.asarray(a,dtype=np.int64)%7
    r,n=K.shape; Ns=7**r
    val=(1.0+2.0*U*np.cos(2*np.pi*np.arange(7)/7.0))
    dig=digits_all(Ns,r); sK=(dig@K)%7
    H=np.empty((Ns,7),dtype=np.float64)
    for lam in range(7):
        v=(sK+lam*a[None,:])%7
        pr=np.ones(Ns,dtype=np.float64)
        for j in range(n): pr*=val[v[:,j]]
        H[:,lam]=pr
    W=np.fft.fftn(H.reshape((7,)*8)).real/(7**8)
    W=W.reshape(Ns,7)
    Z=(1.0+2.0*U)**n/(7**r)
    return W/Z

def R21_array():
    return L.spectrum(21)["Rphi"].astype(np.float64)

def dec(i):
    return list(L.L.decode_mod7(int(i),7))
