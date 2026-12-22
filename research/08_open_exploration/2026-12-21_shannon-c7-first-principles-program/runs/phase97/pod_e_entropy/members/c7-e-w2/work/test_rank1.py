import sys,time
import numpy as np
sys.path.insert(0,'scripts'); import lib97 as L
AD=L.ACosetData(); atoms=L.build_atoms(); N=150; dp=L.dp_closure(AD,N); meta=L.metadata_replay(dp,AD,N)
mbest={n:meta[id(min(dp[n],key=lambda s:s['R']))] for n in dp if dp[n]}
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
rng=np.random.default_rng(970101)
def descend(S,g,a,max_sweeps=4):
 M,n=S.shape; a=a.copy(); c=(S.astype(np.int64)@a)%7; sc=g[c].mean()
 for sw in range(max_sweeps):
  improved=False
  for j in range(n):
   colj=S[:,j].astype(np.int64); old=a[j]; bestsc=sc; bestv=old; bestc=c
   for v in range(7):
    if v==old: continue
    cn=(c + (v-old)*colj)%7; sn=g[cn].mean()
    if sn>bestsc+1e-15:
     bestsc=sn; bestv=v; bestc=cn
   if bestv!=old:
    a[j]=bestv; c=bestc; sc=bestsc; improved=True
  if not improved: break
 return sc,a
for n in (45,72,150):
 bs=min(dp[n],key=lambda s:s['R']); p=bs['p']; t=time.time(); M=30000
 S=sample(bs,M,rng)
 for A in (21,12):
  g=AD.gain_table_float(A); delta=g[1]
  gains=g[S.astype(np.int64)%7]  # M x n gain of each coordinate
  coord=gains.mean(axis=0); j0=int(coord.argmax())
  a0=np.zeros(n,dtype=np.int64); a0[j0]=1
  sc,a=descend(S,g,a0)
  # test independent sample
  S2=sample(bs,M*3,rng); c2=(S2.astype(np.int64)@a)%7; sc2=g[c2].mean()
  coord2=g[S2.astype(np.int64)%7].mean(axis=0).max()
  print(f'n{n} A{A}: delta*pmax={delta*p:.9f} sample coord={coord[j0]:.9f} local={sc:.9f} test_local={sc2:.9f} test_coord={coord2:.9f} support={int((a!=0).sum())} t={time.time()-t:.2f}',flush=True)
