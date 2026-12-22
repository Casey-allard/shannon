#!/usr/bin/env python3
"""Find low-weight row basis of W21 chart for BnB; save basis and all row coords/supports."""
import json, struct
from collections import defaultdict
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
m=json.load(open(OUT/'n30_factor_meta.json')); Z=m['Z']; W0=sum(m['wy0']); W1=sum(m['wy1'])
f=open(OUT/'n30_factor.bin','rb'); Zb,ub,ps=struct.unpack('<3d',f.read(24)); M0,M1,K0,K1=struct.unpack('<4i',f.read(16))
c0=np.frombuffer(f.read(M0*13),dtype=np.int8).reshape(M0,13)%7
w0=np.frombuffer(f.read(M0*8),dtype=np.float64).copy()
c1=np.frombuffer(f.read(M1*13),dtype=np.int8).reshape(M1,13)%7
w1=np.frombuffer(f.read(M1*8),dtype=np.float64).copy()
INV={1:1,2:4,3:5,4:2,5:3,6:6}
def reduce_vec(v,basis):
    v=v.copy()
    for b,p in basis:
        if v[p]:
            v=(v-int(v[p])*b)%7
    return v
# distinct row coefficient patterns with aggregated row weights (already includes W0/2W1? use aggregated separately for both classes)
# We'll build greedy basis using rows sorted by combined mass weight (the class-multiplied weight), picking heavy rows first.
dct=defaultdict(lambda:[0.0,0.0,0.0])  # key coeff tuple -> [class0 raw weight sum? actually aggregate contribution weights]
# For basis choice use weight contribution = W0*sum(u^w) for c0 + 2W1*sum(u^w) for c1 per distinct coeff
for r,w in zip(c0,w0): dct[tuple(int(x) for x in r)][0]+=float(w)
for r,w in zip(c1,w1): dct[tuple(int(x) for x in r)][1]+=float(w)
coeffs=np.array(list(dct.keys()),dtype=np.int64); arr=np.array(list(dct.values()))
mass=arr[:,0]*W0+arr[:,1]*2*W1
order=np.argsort(mass)[::-1]; coeffs=coeffs[order]; mass=mass[order]; arr=arr[order]
basis=[]; picks=[]
for k in range(13):
    for i in range(len(coeffs)):
        v=reduce_vec(coeffs[i],basis)
        if v.any():
            p=int(np.flatnonzero(v)[0]); inv=INV[int(v[p])]; v=(v*inv)%7
            basis.append((v,p)); picks.append(i); break
B=np.array([b for b,p in basis],dtype=np.int64)  # rows are basis vectors in chart
print('basis rows:\n',B)
# express each distinct coeff r as alpha @ B : solve using pivot columns of B
# rref B gives pivot cols; since B rows independent rank13 in F7^13 -> B invertible. Coordinates alpha = r @ B^{-1}.
def inv_mat(A):
    n=A.shape[0]; M=np.hstack([A%7,np.eye(n,dtype=np.int64)])
    for c in range(n):
        idx=np.flatnonzero(M[c:,c]); pr=c+int(idx[0]); M[[c,pr]]=M[[pr,c]]
        M[c]=(M[c]*INV[int(M[c,c])])%7
        rows=np.flatnonzero(M[:,c]); rows=rows[rows!=c]
        if len(rows): M[rows]=(M[rows]-M[rows,c,None]*M[c][None,:])%7
    return M[:,n:]
Binv=inv_mat(B)
alpha=(coeffs@Binv)%7
support_max=np.array([ (np.flatnonzero(a).max() if a.any() else -1) for a in alpha])
# save basis, and W21 chart row coords for all rows (c0,c1) and basis etc
# also need mapping from full φ chart c to values on basis: v_i = c.B_i
# Per distinct coeff: alpha coords, class masses, support_max
np.savez_compressed(OUT/'basis_info.npz',B=B,Binv=Binv,coeffs=coeffs,alpha=alpha,support_max=support_max,
                    agg=arr,mass=mass,picks=np.array(picks))
# cumulative determined weighted mass per depth
cum=np.zeros(14)
for k in range(14):
    mask=support_max<=k-1 if k>0 else support_max<=-1
    cum[k]=mass[mask].sum()
print('depth cumulative weighted mass (incl class weights) raw/Z:',[(k,round(float(cum[k]),5),round(float(cum[k]/Z),4)) for k in range(14)])
print('theta30',1-1/Z-ps,'target good',ps*Z,'total candidate',Z-1)
print('picks supports etc',[(int(picks[i]),int((coeffs[picks[i]]!=0).sum())) for i in range(13)])
