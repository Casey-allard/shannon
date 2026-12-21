import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from f7quot import *
rng=np.random.default_rng(42)
def quotient_eigs(A):
    k,m=A.shape; n=7**m
    S=quotient_S(A)
    v=np.zeros(n); v[S]=1.0
    F=np.fft.fftn(v.reshape((7,)*m))
    lam=F.real.reshape(-1)
    return lam
def hoffman(A):
    k,m=A.shape; n=7**m
    lam=quotient_eigs(A); d=lam[0]
    lmin=lam.min()
    return n*(-lmin)/(d-lmin), d, lmin, lam.max()
outdir=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs')
A=np.load(os.path.join(outdir,'bestA_k4.npy'))
print("bestA |S|",len(quotient_S(A)),"hoffman",hoffman(A))
for trial in range(8):
    while True:
        A=rng.integers(0,7,size=(4,5),dtype=np.int64)
        if is_cube_free_systematic(A): break
    hb,d,lmin,lmax=hoffman(A)
    print("rand |S|",d,"lmin",round(lmin,1),"lmax",round(lmax,1),"hoffman",round(hb,2))
# also optimize min eig? maybe later
