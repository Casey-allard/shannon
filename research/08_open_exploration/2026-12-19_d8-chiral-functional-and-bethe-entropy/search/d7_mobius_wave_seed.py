#!/usr/bin/env python3
"""Phase-locked full-shell wave orderings + greedy MIS seed for the d7 v=[1,1,2,2,2,3,3] quotient."""
import sys,itertools,math,json,random,time
import numpy as np
out=sys.argv[1]; seed=int(sys.argv[2]) if len(sys.argv)>2 else 1
v=[1,1,2,2,2,3,3]; N=117649; pow6=7**np.arange(6)
# x=(0,s0..s5), syndrome s=P x (digits little endian)
sidx=np.arange(N,dtype=np.int64); digs=np.array([(sidx//(7**j))%7 for j in range(6)]).T
x=np.zeros((N,7),dtype=np.int16); x[:,1:]=digs
# connection set S = P(B1)
P=[]
for i in range(6):
 row=[0]*7; row[0]=(-v[i+1])%7; row[i+1]=1; P.append(row)
P=np.array(P)
S=set(tuple(map(int,(np.array(u)@P.T)%7)) for u in itertools.product((0,1,6),repeat=7)); S.discard((0,)*6); Sarr=np.array(sorted(S),dtype=np.int16); Senc=(Sarr@pow6).astype(int)
# full nonzero frequency shell {+-1,+-2,+-3}^7 (all coordinates nonzero)
rng=random.Random(seed); modes=np.array(list(itertools.product((1,2,3,4,5,6),repeat=7)),dtype=np.int16)
phases=np.array([rng.random()*2*math.pi for _ in range(len(modes))],dtype=np.float32)
score=np.zeros(N,dtype=np.float32); chunk=200
for st in range(0,len(modes),chunk):
 w=modes[st:st+chunk]
 th=(x.astype(np.int32)@w.T).astype(np.float32)*(2*math.pi/7)+phases[st:st+chunk][None,:]
 score+=np.cos(th).sum(axis=1)
order=np.argsort(-score)
blocked=np.zeros(N,dtype=np.uint8); chosen=[]; t0=time.time()
for s in order:
 if blocked[s]: continue
 chosen.append(int(s)); blocked[s]=1
 sd=np.array([(int(s)//(7**j))%7 for j in range(6)],dtype=np.int16)
 blocked_arr=(((sd[None,:]+Sarr)%7)@pow6).astype(int)
 # numpy fancy assignment
 blocked[blocked_arr]=1
with open(out,'w') as f: f.write('\n'.join(map(str,chosen))+'\n')
print(json.dumps({'seed':seed,'greedy_cosets':len(chosen),'time_s':time.time()-t0,'out':out}),flush=True)
