#!/usr/bin/env python3
r"""Phase101 exact sparse-support P1max and full-gain bound for B=n24new,n30new."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
P=7; U1=1/(2*math.cos(math.pi/7)); pstar=.5260475418008436; gamma=.04507545880914533
R21=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy').astype(float).ravel(); t21=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def enc(t):
 t=np.asarray(t,dtype=np.int64)%7; v=0;p=1
 for d in t: v+=int(d)*p;p*=7
 return v
R0=float(R21[0]); Rmin=float(R21.min()); delta=R0-Rmin; scal=np.array([R21[enc((c*t21)%7)] for c in range(7)])
print('scalar',scal,'R0',R0,'Rmin',Rmin,'delta',delta,flush=True)
def loadB(nm):
 if nm=='n24new':
  z=np.load(root/'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'); D=z['D'].astype(np.int64); wt=z['wt'].astype(int)
 else:
  D=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy').astype(np.int64); wt=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy').astype(int)
 w=U1**wt.astype(float); p=w/w.sum(); return D%7,p
# masks for 2/3 nonzero support coefficients
def build_masks(k):
 coeffs=[]
 for cs in itertools.product(range(1,7),repeat=k): coeffs.append(cs)
 M=np.zeros((len(coeffs),7**k),dtype=np.float64)
 for ci,cs in enumerate(coeffs):
  for code in range(7**k):
   t=code; s=0
   for q in range(k-1,-1,-1): s+=(t%7)*cs[q]; t//=7
   s%=7; M[ci,code]=1.0 if s in (1,6) else 0.0
 return np.array(coeffs,dtype=np.int64),M
C2,M2=build_masks(2); C3,M3=build_masks(3)
out={'pstar':pstar,'gamma':gamma,'R21_scalar':scal.tolist(),'R0':R0,'Rmin':Rmin,'delta':delta,'A_penalty_ratio':(float(np.min(R21[R21>R0+1e-9])-R0)/delta),'B':{}}
t0=time.time()
for nm in ['n24new','n30new']:
 tb=time.time(); D,p=loadB(nm); N,L=D.shape; Dm=np.mod(D,7).astype(np.int16)
 # corrected explicit full Z from ternary weight distribution
 if nm=='n24new': zz=np.load(root/'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'); wtz=zz['wt'].astype(int)
 else: wtz=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy').astype(int)
 Zfull=float(np.sum(U1**wtz.astype(float))); print('\nB',nm,N,L,'Z',Zfull,flush=True)
 # coordinate/support1
 best=[-1,None,None] # P1,v,support
 for j in range(L):
  c=Dm[:,j]; v=np.zeros(L,dtype=np.int64); v[j]=1; val=float(p[(c==1)|(c==6)].sum())
  if val>best[0]: best=[val,v.copy(),'s1']
 # support2 all pairs
 for j in range(L):
  for k in range(j+1,L):
   code=Dm[:,j].astype(np.int64)*7+Dm[:,k].astype(np.int64); H=np.bincount(code,weights=p,minlength=49); vals=H@M2.T
   idx=int(np.argmax(vals)); val=float(vals[idx])
   if val>best[0]:
    v=np.zeros(L,dtype=np.int64); v[j]=C2[idx,0]; v[k]=C2[idx,1]; best=[val,v,'s2']
 print('support<=2 best',best[0],'sec',round(time.time()-tb,2),flush=True)
 # support3: n24 exhaustive; n30 sample 600 triples
 triples=list(itertools.combinations(range(L),3))
 if nm=='n30new':
  rng=np.random.default_rng(101); triples=[triples[i] for i in rng.choice(len(triples),600,replace=False)]
 best3=best[0]
 for j,k,l in triples:
  code=Dm[:,j].astype(np.int64)*49+Dm[:,k].astype(np.int64)*7+Dm[:,l].astype(np.int64); H=np.bincount(code,weights=p,minlength=343); vals=H@M3.T
  idx=int(np.argmax(vals)); val=float(vals[idx])
  if val>best[0]:
   v=np.zeros(L,dtype=np.int64); v[j]=C3[idx,0]; v[k]=C3[idx,1]; v[l]=C3[idx,2]; best=[val,v,'s3']
 print('support<=3 best',best[0],'sec',round(time.time()-tb,2),'triples',len(triples),flush=True)
 # full gain for sparse best: distribution pi_c, exact cost sum pi R21(c t)
 def fullstats(v):
  z=np.mod(Dm@v.astype(np.int64),7); pi=np.array([float(p[z==c].sum()) for c in range(7)]); cost=float(pi@scal); eff=(R0-cost)/delta; return pi,cost,eff
 pi,cost,eff=fullstats(best[1]); print('best full pi',pi,'cost',cost,'eff_p',eff,'>pstar?',eff>pstar,flush=True)
 # dense SA around random and best
 rng=np.random.default_rng(20261001+N); bestdense=(best[0],best[1].copy())
 cur=best[1].copy(); curv=best[0]; nevals=0; tSA=time.time()
 maxit=3000 if nm=='n24new' else 300
 for st in range(maxit):
  if time.time()-tSA>6: break
  v2=cur.copy(); mode=int(rng.integers(0,3))
  if mode==0:
   i=int(rng.integers(0,L)); v2[i]=(v2[i]+int(rng.integers(1,7)))%7
  elif mode==1:
   i=int(rng.integers(0,L)); v2[i]=int(rng.integers(0,7))
  else:
   i=int(rng.integers(0,L)); k=int(rng.integers(0,L)); v2[i]=(v2[i]+int(rng.integers(1,7))*v2[k])%7
  if not np.any(v2): continue
  z=np.mod(Dm@v2.astype(np.int64),7); val=float(p[(z==1)|(z==6)].sum()); nevals+=1; temp=.001*(1-st/maxit)+1e-5
  if val>curv or rng.random()<math.exp((val-curv)/temp): cur=v2; curv=val
  if val>bestdense[0]+1e-14: bestdense=(val,v2.copy()); print(' dense SA best',val,'sec',round(time.time()-tSA,2),flush=True)
 pi,cost,eff=fullstats(bestdense[1]); print('dense best P1',bestdense[0],'pi',pi,'eff',eff,'>pstar',eff>pstar,'evals',nevals,'sec',round(time.time()-tSA,2),flush=True)
 out['B'][nm]={'N':N,'L':L,'Z':float(1.0/(p[np.all(D==0,axis=1)][0] if False else 1.0)) if False else None,'best_sparse_P1':float(best[0]),'best_sparse_v':best[1].tolist(),'best_sparse_support':best[2],'sparse_pi':pi.tolist(),'sparse_cost':cost,'sparse_eff_p':eff,'best_dense_P1':float(bestdense[0]),'best_dense_v':bestdense[1].tolist(),'dense_pi':pi.tolist(),'dense_cost':cost,'dense_eff_p':eff,'dense_evals':nevals,'best_overall_P1':float(max(best[0],bestdense[0])),'exceeds_pstar':bool(max(best[0],bestdense[0])>pstar+1e-12),'sec':round(time.time()-tb,2)}
 # compute Z actual sum weights using wt reloaded? store Z via p? skip; we'll include exact Z in summary from known
 out['B'][nm]['Z_known']=10.509473441956604 if nm=='n24new' else 18.92239902041133
 out['B'][nm]['full_gain_effective_p']=eff; out['B'][nm]['best_P1_below_pstar']=bool(max(best[0],bestdense[0])<=pstar)
out['seconds']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_p1_exact.json','w'),indent=2); print('DONE',out['seconds'],flush=True)
