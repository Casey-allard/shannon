import sys,time
import numpy as np
sys.path.insert(0,'scripts'); import lib97 as L
AD=L.ACosetData(); atoms=L.build_atoms(); N=150; dp=L.dp_closure(AD,N); meta=L.metadata_replay(dp,AD,N)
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
rng=np.random.default_rng(970202)
def descend(S,g,a,max_sweeps=6):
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
for n in (45,72):
 bs=min(dp[n],key=lambda s:s['R']); t=time.time(); M=40000
 S=sample(bs,M,rng); Si=S.astype(np.int64)
 for A in (21,12):
  g=AD.gain_table_float(A); delta=g[1]
  gains=g[Si%7]; coord=gains.mean(axis=0); j0=int(coord.argmax()); base=coord[j0]
  res=[('coord',base,1)]
  # support2 exhaustive
  vals=np.array([0,1,6])
  bestpair=(-1,None)
  for i in range(n):
   yi=Si[:,i]
   for j in range(i+1,n):
    yj=Si[:,j]
    # map 0,1,6 -> index 0,1,2: use lookup
    li=np.where(yi==0,0,np.where(yi==1,1,2)); lj=np.where(yj==0,0,np.where(yj==1,1,2))
    cnt=np.bincount(li*3+lj,minlength=9).astype(float)/M
    # evaluate coefficient pairs
    for ci in range(7):
     for cj in range(7):
      if ci==0 and cj==0: continue
      gm=np.array([[g[(ci*u+cj*v)%7] for v in vals] for u in vals])
      sc=float((cnt*gm.ravel()).sum())
      if sc>bestpair[0]: bestpair=(sc,(i,j,ci,cj))
  res.append(('pair',bestpair[0],bestpair[1]))
  for k in range(3):
   a=np.zeros(n,dtype=np.int64)
   if k==0:
    supp=rng.choice(n,size=3,replace=False); a[supp]=rng.integers(1,7,size=3)
   else:
    a=rng.integers(0,7,size=n)
   sc,aa=descend(S,g,a); res.append(('rand',sc,int((aa!=0).sum())))
  sc_best=max(r[1] for r in res)
  print(f'n{n} A{A}: target={delta*bs["p"]:.9f} coord={base:.9f} best={sc_best:.9f} diff={sc_best-base:+.2e} res={[(r[0],round(r[1]-base,8),r[2] if r[0]!="pair" else r[2]) for r in res]} t={time.time()-t:.1f}',flush=True)
 # Hmax search
 besth=0
 for st in range(4):
  b=np.zeros(n,dtype=np.int64)
  if st==0:
   per=(Si==0).mean(axis=0); b[int(per.argmax())]=1
  elif st==1:
   b[rng.choice(n,size=2,replace=False)]=rng.integers(1,7,size=2)
  else:
   b=rng.integers(0,7,size=n)
  c=(Si@b)%7; score=(c==0).mean()
  for sw in range(5):
   imp=False
   for j in range(n):
    colj=Si[:,j]; old=b[j]; bsco=score; bv=old; bc=c
    for v in range(7):
     if v==old: continue
     cn=(c+(v-old)*colj)%7; sn=(cn==0).mean()
     if sn>bsco+1e-15: bsco=sn; bv=v; bc=cn
    if bv!=old: b[j]=bv; c=bc; score=bsco; imp=True
   if not imp: break
  besth=max(besth,score)
 print(f'n{n} Hmax_sample={besth:.6f} L_sample={1-besth:.6f} t={time.time()-t:.1f}',flush=True)
