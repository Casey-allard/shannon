import sys,time
import numpy as np
sys.path.insert(0,'scripts'); import lib97 as L
AD=L.ACosetData(); atoms=L.build_atoms(); N=150; dp=L.dp_closure(AD,N); meta=L.metadata_replay(dp,AD,N)
Kcache={}
def build_K(s):
 key=id(s)
 if key in Kcache: return Kcache[key]
 op=s['op']
 if op[0]=='atom':
  K=L.K_ATOM[op[1]].astype(np.int64)%7
 elif op[0]=='add':
  a=build_K(s['children'][0]); b=build_K(s['children'][1]); n1=a.shape[1]; n2=b.shape[1]
  K=np.zeros((a.shape[0]+b.shape[0],n1+n2),dtype=np.int64)
  K[:a.shape[0],:n1]=a; K[a.shape[0]:,n1:]=b
 elif op[0]=='f2':
  A=op[1]; sc=s['children'][0]; KB=build_K(sc); j=meta[id(sc)]['j']; KA=L.K_ATOM[A].astype(np.int64)%7
  nB=KB.shape[1]; rA=KA.shape[0]
  U=np.zeros((rA,nB),dtype=np.int64); U[:,j]=(-L.TVEC[A])%7
  K=np.zeros((rA+KB.shape[0],nB+KA.shape[1]),dtype=np.int64)
  K[:rA,:nB]=U; K[:rA,nB:]=KA; K[rA:,:nB]=KB
 Kcache[key]=K
 return K
def nullspace_basis(K):
 # K r x n over F7; return N n x (n-r) basis of {y: K y=0}
 A=(K%7).copy(); r,n=A.shape; piv=[]; row=0
 for c in range(n):
  if row>=r: break
  idx=np.nonzero(A[row:,c])[0]
  if len(idx)==0: continue
  pr=row+int(idx[0]); A[[row,pr]]=A[[pr,row]]
  inv=P95inv=int(A[row,c]);
  # inverse mod7
  inv=pow(int(A[row,c]),-1,7)
  A[row]=(A[row]*inv)%7
  rows=np.nonzero(A[:,c])[0]; rows=rows[rows!=row]
  if len(rows): A[rows]=(A[rows]-A[rows,c,None]*A[row][None,:])%7
  piv.append(c); row+=1
 free=[c for c in range(n) if c not in piv]
 N=np.zeros((n,len(free)),dtype=np.int64)
 for k,f in enumerate(free):
  N[f,k]=1
  for i,p in enumerate(piv): N[p,k]=(-A[i,f])%7
 return N,piv
# sampler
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
rng=np.random.default_rng(970303)
for n in (45,72,150):
 bs=min(dp[n],key=lambda s:s['R']); K=build_K(bs); Nmat,piv=nullspace_basis(K); d=Nmat.shape[1]
 t=time.time(); M=30000; S=sample(bs,M,rng).astype(np.int64)
 Z=(S@Nmat)%7
 print('n',n,'shape',K.shape,'rank',len(piv),'d',d,'t sample',round(time.time()-t,1),flush=True)
 # verify Z rows span d? rank rows sample
 besth=0; bestw=None
 starts=[]
 starts.append(None)
 for st in range(4):
  if st==0:
   per=(Z==0).mean(axis=0); w=np.zeros(d,dtype=np.int64); w[int(per.argmax())]=1
  elif st==1:
   w=np.zeros(d,dtype=np.int64); w[rng.choice(d,size=2,replace=False)]=rng.integers(1,7,size=2)
  else:
   w=rng.integers(0,7,size=d)
  c=(Z@w)%7; score=(c==0).mean()
  for sw in range(6):
   imp=False
   for j in range(d):
    colj=Z[:,j]; old=w[j]; bsco=score; bv=old; bc=c
    for v in range(7):
     if v==old: continue
     if v==0 and int((w!=0).sum())==1: continue
     cn=(c+(v-old)*colj)%7; sn=(cn==0).mean()
     if sn>bsco+1e-15: bsco=sn; bv=v; bc=cn
    if bv!=old: w[j]=bv; c=bc; score=bsco; imp=True
   if not imp: break
  if score>besth: besth=score; bestw=w.copy()
  print('  start',st,'H',score,'support',int((w!=0).sum()),flush=True)
 print(f'n{n} Hmax_sample={besth:.6f} L={1-besth:.6f} t_total={time.time()-t:.1f}',flush=True)
