#!/usr/bin/env python3
import numpy as np, json, itertools
from collections import Counter
pts = []
for line in open("seed_d5_M367.txt"):
    s=line.split()
    if s: pts.append([int(x) for x in s])
pts=np.array(pts,dtype=np.int64)
print("n",len(pts))
for j in range(5):
    print("coord",j,Counter(pts[:,j].tolist()))
# build offsets
offs=[]
for o in itertools.product([0,1,6],repeat=5):
    if any(o): offs.append(o)
offs=np.array(offs,dtype=np.int64)
N=16807
pow7=np.array([7**i for i in range(5)],dtype=np.int64)
idx=pts@pow7
inS=np.zeros(N,dtype=bool); inS[idx]=True
tight=np.zeros(N,dtype=np.int32)
dig=np.zeros((N,5),dtype=np.int64)
for j in range(5): dig[:,j]=(np.arange(N)//pow7[j])%7
for p in idx:
    nb=((dig+dig[p])%7)@pow7
    # wait: neighbors of p are p+offsets, not p+all vertices! bug
