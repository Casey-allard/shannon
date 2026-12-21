#!/usr/bin/env python3
"""Cyclic d=7 torus-lattice search: R = <g> <= (Z/M)^7, |R|=M.
Condition: for all k=1..M-1: max_i cyc(k g_i, M) >= ceil(2M/7).
"""
import numpy as np, math, time

def factor(n):
    f=[]; x=n; p=2
    while p*p<=x:
        if x%p==0:
            f.append(p)
            while x%p==0: x//=p
        p+=1
    if x>1: f.append(x)
    return f

def order_g(g,M):
    # order of vector g in (Z/M)^7 = lcm_i M/gcd(M,g_i)
    o=1
    for x in g:
        d=math.gcd(int(x),M); o=o*(M//d)//math.gcd(o,M//d)
    return o

def min_cyc(g,M):
    g=np.asarray(g,dtype=np.int64)
    k=np.arange(1,M,dtype=np.int64)[:,None]
    R=(k*g[None,:])%M
    cyc=np.minimum(R,M-R)
    return int(cyc.max(axis=1).min())

def eval_all(g,M):
    """return array m_k = max_i cyc(k g_i) for k=1..M-1"""
    g=np.asarray(g,dtype=np.int64)
    k=np.arange(1,M,dtype=np.int64)[:,None]
    R=(k*g[None,:])%M
    cyc=np.minimum(R,M-R)
    return cyc.max(axis=1)

if __name__=='__main__':
    import sys
    rng=np.random.default_rng(1)
    for M in [3907, 4001, 4093]:
        t=(2*M+6)//7
        g=rng.integers(0,M,size=7); g[0]=1
        arr=eval_all(g,M)
        bad=arr<t
        print('M',M,'t',t,'order',order_g(g,M),'min',int(arr.min()),'#bad',int(bad.sum()),'mean',float(arr.mean()), flush=True)
        vals=np.sort(arr)
        print('  smallest 15 m_k:', vals[:15].tolist(), 'count<2M/7', int((arr < 2*M/7).sum()))
