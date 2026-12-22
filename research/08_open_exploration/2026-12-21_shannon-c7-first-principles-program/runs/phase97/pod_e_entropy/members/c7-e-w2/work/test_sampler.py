import sys,time
from pathlib import Path
import numpy as np
sys.path.insert(0,'scripts'); import lib97 as L
AD=L.ACosetData(); atoms=L.build_atoms(); dp=L.dp_closure(AD,600); meta=L.metadata_replay(dp,AD,600)
mbest={n:meta[id(min(dp[n],key=lambda s:s['R']))] for n in dp if dp[n]}
# precompute coset probs
crows={}; cprob={}
for A in L.F2_A:
 for c in (0,1,6):
  rows,wt=AD._get(A,c); w=L.U1**wt.astype(float); p=w/w.sum(); crows[(A,c)]=rows; cprob[(A,c)]=p
def sample(s,M,rng):
 op=s['op']
 if op[0]=='atom':
  a=atoms[op[1]]; idx=rng.choice(len(a['D']),size=M,p=a['p_row']); return a['D'][idx].astype(np.int8)
 if op[0]=='add':
  return np.concatenate([sample(s['children'][0],M,rng),sample(s['children'][1],M,rng)],axis=1)
 if op[0]=='f2':
  A=op[1]; sc=s['children'][0]; y=sample(sc,M,rng); j=meta[id(sc)]['j']; v=y[:,j].astype(np.int64)%7
  x=np.empty((M,A),dtype=np.int8)
  for cc in (0,1,6):
   mask=v==cc
   if mask.any():
    rows=crows[(A,cc)]; p=cprob[(A,cc)]
    idx=rng.choice(len(rows),size=int(mask.sum()),p=p); x[mask]=rows[idx]
  return np.concatenate([y,x],axis=1)
rng=np.random.default_rng(970001)
for n in (24,33,45,54,72,150,300,600):
 bs=min(dp[n],key=lambda s:s['R']); t=time.time()
 M=20000
 S=sample(bs,M,rng)
 pnz=(S!=0).mean(axis=0)
 print('n',n,'M',M,'sample pnz max',pnz.max(),'exact pmax',mbest[n]['j'],bs['p'],'argmax sample',pnz.argmax(),'t',round(time.time()-t,2), 'nonzero coord mean diff at j', abs(pnz[mbest[n]['j']]-bs['p']))
