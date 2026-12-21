#!/usr/bin/env python3
"""Scan D7-translation-invariant P3-fitting 3-tensors: f(a,b), a,b in {-1,0,1}, f(0,0)=1.
Compute mode flattening ranks from Fourier support (rank = # distinct k+l / k-m / ...)."""
import sys, itertools, json, os
sys.dont_write_bytecode=True
import numpy as np
N=7
w=np.exp(2j*np.pi/N); om=np.exp(-2j*np.pi/N)
# f[a_index,b_index], a=y-x, b=z-x, indices -1,0,1 -> store dict
def ranks(f):
    # Fourier transform F(k,l)=sum_{a,b} f(a,b) w? compute directly
    F=np.zeros((N,N),dtype=complex)
    for k in range(N):
        for l in range(N):
            s=0
            for a in (-1,0,1):
                for b in (-1,0,1):
                    s+=f[(a,b)]*np.exp(2j*np.pi*(k*a+l*b)/N)
            F[k,l]=s
    def nz(x): return abs(x)>1e-8
    # mode1 rank = distinct k+l mod N with some F nonzero? derive: T(x,y,z)=f(y-x,z-x). mode1 flattening rows x; Fourier in (y,z)? Let's just check formula numerically later.
    s1=set((k+l)%N for k in range(N) for l in range(N) if nz(F[k,l]))
    # mode2: fix y; let a=y-x, b=z-x. Fourier transform in x,z with y fixed? simpler compute direct ranks via SVD.
    T=np.zeros((N,N,N),dtype=complex)
    for x in range(N):
        for a in (-1,0,1):
            for b in (-1,0,1):
                T[x,(x+a)%N,(x+b)%N]=f[(a,b)]
    rs=[]
    for m in range(3):
        M=np.moveaxis(T,m,0).reshape(N,-1)
        rs.append(int(np.linalg.matrix_rank(M,tol=1e-7)))
    return tuple(rs), s1

def main():
    from collections import Counter
    dis=Counter(); examples={}
    for bits in itertools.product((0,1),repeat=8):
        f={(0,0):1}
        it=iter(bits)
        for a in (-1,0,1):
            for b in (-1,0,1):
                if (a,b)!=(0,0): f[(a,b)]=next(it)
        r,s1=ranks(f)
        dis[r]+=1
        examples.setdefault(r, f)
    print('distribution of rank triples over 256 boolean circulant P3 tensors:')
    for r,c in sorted(dis.items()): print(r,c)
    out={'distribution':{str(k):v for k,v in sorted(dis.items())},
         'examples':{str(k):{str(kk):vv for kk,vv in v.items()} for k,v in examples.items()}}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','p3_circulant_scan.json'),'w') as fh: json.dump(out,fh,indent=1)
if __name__=='__main__': main()
