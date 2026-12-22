#!/usr/bin/env python3
r"""Phase102 n30new factor-decomposed P1/full search: exhaustive over a (D9 functional) for each b via nested F2 cosets."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
P=7; U1=1/(2*math.cos(math.pi/7)); pstar=.5260475418008436
R21=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy').astype(float).ravel(); t21=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def enc(t):
 t=np.asarray(t,dtype=np.int64)%7; v=0;p=1
 for d in t: v+=int(d)*p;p*=7
 return v
scal=np.array([R21[enc((c*t21)%7)] for c in range(7)]); R0=float(scal[0]); delta=R0-float(scal.min())
# D9 and cosets n21 0,+,- via MITM coset21; use Phase101/100 builder
K21=np.array(json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))['n21_current_D7721']['K_rows'],dtype=np.int64)
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
SLd=np.zeros((7,len(D10)),dtype=np.int64); SRd=np.zeros((7,len(D11)),dtype=np.int64)
for q in range(7): SLd[q]=((D10.astype(np.int16)@K21[q,:10].astype(np.int16))%7).astype(np.int64); SRd[q]=((D11.astype(np.int16)@K21[q,10:].astype(np.int16))%7).astype(np.int64)
codeL=np.zeros(len(D10),dtype=np.int64); codeR=np.zeros(len(D11),dtype=np.int64)
for q in range(7): codeL+=SLd[q]*(7**q); codeR+=SRd[q]*(7**q)
ordL=np.argsort(codeL,kind='stable'); uq,st,ct=np.unique(codeL[ordL],return_index=True,return_counts=True); mp={int(c0):(int(s),int(n)) for c0,s,n in zip(uq,st,ct)}
def coset21(t):
 t=np.asarray(t,dtype=np.int64)%7; need=((t[:,None]-SRd)%7); needc=np.zeros(len(D11),dtype=np.int64)
 for q in range(7): needc+=need[q]*(7**q)
 blocks=[]
 for j,cc0 in enumerate(needc.tolist()):
  info=mp.get(cc0)
  if info:
   s,n=info; li=ordL[s:s+n]; blocks.append(np.concatenate([D10[li],np.tile(D11[j],(n,1))],axis=1).astype(np.int8))
 return np.concatenate(blocks,axis=0)
C=[coset21(np.zeros(7,dtype=np.int64)),coset21(t21),coset21((-t21)%7)]
print('cosets',[len(x) for x in C],flush=True)
# D9 rows: K9 inner rows known from lib96 build_B('n9')? use L96
sys.path.insert(0,str(root/'phase96/pod_e_entropy/members/c7-b-w1/scripts')) if False else None
sys.path.insert(0,str(root/'phase96/pod_e_entropy/members/c7-e-w1/scripts')); import lib96 as L96
B9=L96.build_B('n9'); D9=np.asarray(B9['D'],dtype=np.int64)%7; wt9=B9['wt']; w9=U1**wt9.astype(float); p9=w9/w9.sum(); print('D9',D9.shape,flush=True)
# map n30new y-coordinate5 syndrome to coset: K30 top [U,K21] with U? Phase94 record U[:,5]=-t*, D: K21 x=-U y=+t* y5. Build row groups by y5 value; key 0->zero,1->plus,6->minus
yval=np.mod(D9[:,5],7); g_idx=np.where(yval==0,0,np.where(yval==1,1,2))
# conditional coset weights normalized
X=[(C[i].astype(np.int64)%7) for i in range(3)]; wx=[(U1**np.sum(C[i]!=0,axis=1)).astype(float) for i in range(3)]; wx=[w/w.sum() for w in wx]
# effective a coordinates on span D9 using RREF basis
def rref(A):
 A=np.array(A,dtype=np.int64)%7; piv=[]; r=0
 for col in range(A.shape[1]):
  ii=next((i for i in range(r,len(A)) if A[i,col]),None)
  if ii is None: continue
  A[[r,ii]]=A[[ii,r]]; A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]: A[i]=(A[i]-int(A[i,col])*A[r])%7
  piv.append(col); r+=1
  if r==len(A): break
 return A[:r],piv
# coordinates of each D9 row in a basis of span: use pivot columns of RREF of D9; values on pivot columns determine functional
B9r,piv9=rref(D9); Yeff=np.mod(D9[:,piv9],7).astype(np.int8); print('D9 eff dims',len(piv9),piv9,flush=True)
# all a_eff in F7^d9
d9=len(piv9); N_a=7**d9
allA=np.empty((N_a,d9),dtype=np.int8); tmp=np.arange(N_a,dtype=np.int64)
for q in range(d9): allA[:,q]=(tmp%7).astype(np.int8); tmp//=7
AY=np.empty((47,N_a),dtype=np.int8)
for iy in range(len(D9)): AY[iy]=(allA@Yeff[iy])%7
print('AY built',AY.shape,flush=True)
# precompute for each y row its group and p9
def eval_b(b):
 b=np.asarray(b,dtype=np.int64)%7
 h=[]
 for g in range(3):
  z=np.mod(X[g]@b,7); h.append(np.bincount(z,weights=wx[g],minlength=7))
 # for each y row compute vector over all a: p9[iy]*(h_g[1-ay]+h_g[6-ay])
 P=np.zeros(N_a)
 for iy in range(len(D9)):
  g=g_idx[iy]; hh=h[g]; ay=AY[iy].astype(np.int64)
  P+=p9[iy]*(hh[(1-ay)%7]+hh[(6-ay)%7])
 idx=int(np.argmax(P)); return float(P[idx]),idx
# verify coordinate b=0, a=e? and b=e13 etc against direct D30 rows
# load direct D30/p to verify random a,b and full pi
D30=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy').astype(np.int64)%7; wt30=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy').astype(int); w30=U1**wt30.astype(float); p30=w30/w30.sum()
def direct_eval(a_eff,b):
 b=np.asarray(b,dtype=np.int64)%7; a=np.zeros(9,dtype=np.int64); a[piv9]=a_eff
 vals=np.mod(D30[:,:9]@a + D30[:,9:]@b,7); pi=np.array([float(p30[vals==c].sum()) for c in range(7)]); return pi[1]+pi[6],pi
rng=np.random.default_rng(20261002); print('verify nested vs direct',flush=True)
for _ in range(3):
 b=rng.integers(0,7,size=21); val,ia=eval_b(b); ae=allA[ia]; dv,pi=direct_eval(ae,b); print(' check',val,dv,val-dv,flush=True)
# search b: coordinates, random, SA/hillclimb with exhaustive a
out={'pstar':pstar,'gamma':.04507545880914533,'scalar_R21':scal.tolist(),'R0':R0,'delta':delta,'d9':d9,'N_a':N_a,'verify':True,'search':{}}
t0=time.time(); best=(-1,None,None) # P1,b,a_idx
for j in range(21):
 b=np.zeros(21,dtype=np.int64); b[j]=1; val,ia=eval_b(b)
 if val>best[0]: best=(val,b.copy(),ia)
print('coords best',best[0],'sec',round(time.time()-t0,2),flush=True)
# random b count 250 (each eval ~? measure)
nr=250; maxit=1200; t1=time.time(); evals=0
for _ in range(nr):
 if time.time()-t1>18: break
 b=rng.integers(0,7,size=21); val,ia=eval_b(b); evals+=1
 if val>best[0]: best=(val,b.copy(),ia); print(' random best',val,'sec',round(time.time()-t1,2),flush=True)
print('random done',nr,'evals',evals,'best',best[0],'sec',round(time.time()-t1,2),flush=True)
# SA/hillclimb on b from best and restarts
cur=best[1].copy(); curv=best[0]
for st in range(maxit):
 if time.time()-t1>30: break
 b2=cur.copy(); mode=int(rng.integers(0,3))
 if mode==0:
  i=int(rng.integers(0,21)); b2[i]=(b2[i]+int(rng.integers(1,7)))%7
 elif mode==1:
  i=int(rng.integers(0,21)); b2[i]=int(rng.integers(0,7))
 else:
  i=int(rng.integers(0,21)); k=int(rng.integers(0,21)); b2[i]=(b2[i]+int(rng.integers(1,7))*b2[k])%7
 if not np.any(b2): continue
 val,ia=eval_b(b2); evals+=1; temp=.001*(1-st/maxit)+2e-5
 if val>curv or rng.random()<math.exp((val-curv)/temp): cur=b2; curv=val
 if val>best[0]+1e-14: best=(val,b2.copy(),ia); print(' SA best',val,'sec',round(time.time()-t1,2),flush=True)
# full gain for best
bestb=best[1]; bestae=allA[best[2]]; p1full,pi=direct_eval(bestae,bestb); cost=float(pi@scal); eff=(R0-cost)/delta
print('BEST P1',best[0],'direct',p1full,'pi',pi,'cost',cost,'eff',eff,'>pstar',eff>pstar,'evals',evals,'sec',round(time.time()-t0,1),flush=True)
out['search']={'best_P1':best[0],'direct_P1':p1full,'best_b':bestb.tolist(),'best_a_eff':bestae.tolist(),'best_a_full9': [int(allA[best[2]][list(piv9).index(q)]) if q in piv9 else 0 for q in range(9)],'pi':pi.tolist(),'cost':cost,'eff_p':eff,'exceeds_pstar':bool(eff>pstar+1e-12),'evals':evals,'seconds':round(time.time()-t0,1),'best_coord':best[0]}
out['seconds']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_nested_p1.json','w'),indent=2); print('DONE',flush=True)
