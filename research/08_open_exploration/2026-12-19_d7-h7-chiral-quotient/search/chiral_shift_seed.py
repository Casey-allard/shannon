#!/usr/bin/env python3
"""Greedy chiral-shift lift of a d6 witness into a d7 |H|=7 quotient: x=(t,y) -> coset P x = y - t w_tail."""
import sys,itertools,random
import numpy as np
v=tuple(map(int,sys.argv[1].split(','))); d6file=sys.argv[2]; out=sys.argv[3]; trials=int(sys.argv[4]) if len(sys.argv)>4 else 5
pts=np.loadtxt(d6file,dtype=np.int64); p=next(i for i,x in enumerate(v) if x); w=np.array(v[p:]+v[:p]); w=w*pow(int(w[0]),5,7)%7; wr=w[1:]
P=[]
for i in range(6):
 row=[0]*7; row[0]=(-int(w[i+1]))%7; row[i+1]=1; P.append(row)
P=np.array(P); pow6=7**np.arange(6)
D=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
Sdigs=set()
for u in itertools.product([0,1,6],repeat=7): Sdigs.add(tuple(map(int,np.array(u)@P.T%7)))
Sdigs.discard((0,0,0,0,0,0)); Sarr=np.array(sorted(Sdigs),dtype=np.int16)
shifts=(pts[None,:,:]-np.arange(7)[:,None,None]*wr[None,None,:])%7
best=[]; bestcnt=0
for trial in range(trials):
 order=list(range(len(pts))); random.Random(trial+1).shuffle(order); blocked=set(); used=set(); chosen=[]
 for i in order:
  ci=shifts[:,i,:]@pow6; ok=[int(x) not in blocked and int(x) not in used for x in ci]
  if any(ok):
   t=ok.index(True); s=shifts[t,i,:].astype(np.int16); used.add(int(ci[t])); chosen.append(int(ci[t])); blocked.update((((s[None,:]+Sarr)%7)@pow6).astype(int).tolist())
 if len(chosen)>bestcnt: bestcnt=len(chosen); best=chosen
open(out,'w').write('\n'.join(map(str,best))+'\n'); print('v',v,'seed_cosets',bestcnt,'out',out)
