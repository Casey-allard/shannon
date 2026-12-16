#!/usr/bin/env python3
"""r2_attack_extremal: spot-check extremal_additive numbers on the d=2 witness."""
import json, itertools, sys, numpy as np
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
words=[tuple(w) for w in json.load(open(CERT+'/witness_k2_10.json'))['words']]
S=set(words); print('M',len(S))
# sumset in Z7^2
ss=set()
for a in S:
    for b in S: ss.add(((a[0]+b[0])%7,(a[1]+b[1])%7))
print('|S+S|',len(ss))
# product in F49 = F7[x]/(x^2-3): (a+bx)(c+dx) = ac+3bd + (ad+bc)x
prod=set()
for a in S:
    for b in S:
        prod.add(((a[0]*b[0]+3*a[1]*b[1])%7,(a[0]*b[1]+a[1]*b[0])%7))
print('|S*S|',len(prod))
# additive energy
from collections import Counter
r=Counter()
for a in S:
    for b in S: r[((a[0]-b[0])%7,(a[1]-b[1])%7)]+=1
E=sum(v*v for v in r.values()); print('E+',E)
# affine hyperplane max occupancy in F7^2: lines {x: a.x=c}
allv=[(a,b) for a in range(7) for b in range(7)]
best=0
for direction in range(8):  # projective directions (1,t) t=0..6 plus (0,1)
    if direction<7:
        nvec=(1,direction); norm=1
    else: nvec=(0,1); norm=1
    # lines: nvec.x = c for c 0..6 -> only 7 lines per direction
    for c in range(7):
        cnt=sum(1 for x in S if (nvec[0]*x[0]+nvec[1]*x[1])%7==c)
        best=max(best,cnt)
print('max affine line occupancy',best)
# also count total independent sets of C7^2 by brute? quick via 7x7 enumeration on 49 bits is too big; use transfer
