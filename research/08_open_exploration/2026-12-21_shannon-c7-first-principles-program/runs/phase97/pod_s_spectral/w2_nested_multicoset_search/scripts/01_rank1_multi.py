#!/usr/bin/env python3
r"""Phase97 exact rank1 multi-column U=t_A v^T search on nested B' records (n45..n72)."""
import itertools,json,math,sys,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
P=7; U1=1/(2*math.cos(math.pi/7))
# import Phase96 library for factor D tables
sys.path.insert(0,str(root/'phase96/pod_e_entropy/members/c7-e-w1/scripts'))
import lib96 as L96
# Phase95 w5 candidates
w5=json.load(open(root/'phase95/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase95_single_column_audit.json'))
cand_by_n={c['n']:c for c in w5['candidates']}
# spectra
R21=np.load(root/'phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy').astype(float).ravel()
# n12 spectrum from our Phase95 output (same as Phase95 w1)
spec95=json.load(open(root/'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))
R12=np.array([z['Rphi_coset'] for z in spec95['spectrum']],dtype=float)
TSTAR={'n21':np.array([0,0,3,0,0,6,0],dtype=np.int64),'n12':np.array([0,0,0,5],dtype=np.int64)}
def encvec(t):
 t=np.asarray(t,dtype=np.int64)%7; v=0; p=1
 for d in t: v+=int(d)*p; p*=7
 return v
def scalar_table(Aname):
 R=R21 if Aname=='n21' else R12; t=TSTAR[Aname]; return np.array([R[encvec((-c*t)%7)] for c in range(7)]),R
# coset rows for Aold n21/n12 at 0,+t,-t
def build_coset_rows(Aname,c):
 t=(c*TSTAR[Aname])%7; code=encvec(t)
 if Aname=='n21':
  # use lib96 Phase94 engine? reuse our MITM coset builder
  D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
  K=np.array(json.load(open(root/'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))['n21_current_D7721']['K_rows'],dtype=np.int64); SLd=np.zeros((7,len(D10)),dtype=np.int64); SRd=np.zeros((7,len(D11)),dtype=np.int64)
  for q in range(7):
   SLd[q]=((D10.astype(np.int16)@K[q,:10].astype(np.int16))%7).astype(np.int64); SRd[q]=((D11.astype(np.int16)@K[q,10:].astype(np.int16))%7).astype(np.int64)
  codeL=np.zeros(len(D10),dtype=np.int64); codeR=np.zeros(len(D11),dtype=np.int64)
  for q in range(7): codeL+=SLd[q]*(7**q); codeR+=SRd[q]*(7**q)
  ordL=np.argsort(codeL,kind='stable'); uq,st,ct=np.unique(codeL[ordL],return_index=True,return_counts=True); mp={int(c0):(int(s),int(n)) for c0,s,n in zip(uq,st,ct)}
  need=((t[:,None]-SRd)%7); needc=np.zeros(len(D11),dtype=np.int64)
  for q in range(7): needc+=need[q]*(7**q)
  blocks=[]
  for j,cc in enumerate(needc.tolist()):
   info=mp.get(cc)
   if info:
    s,n=info; li=ordL[s:s+n]; blocks.append(np.concatenate([D10[li],np.tile(D11[j],(n,1))],axis=1).astype(np.int8))
  return np.concatenate(blocks,axis=0)
 else:
  T=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); K=spec95['K12_rows']; K=np.array(K,dtype=np.int64)
  S=(T.astype(np.int16)@K.T.astype(np.int16))%7; cc=np.zeros(len(T),dtype=np.int64)
  for q in range(4): cc+=S[:,q].astype(np.int64)*(7**q)
  return T[cc==code]
A_cosets={}
for Aname in ['n21','n12']:
 arr=[]
 for c in [0,1,6]:
  rows=build_coset_rows(Aname,c); w=U1**np.sum(rows!=0,axis=1); wx=w/w.sum(); arr.append((rows,wx,U1**np.sum(rows!=0,axis=1).sum())); print('coset',Aname,c,'size',len(rows),flush=True)
 A_cosets[Aname]=arr
# target sources: (n_out, outer A, Bn)
targets=[(45,'n21',24),(54,'n12',42),(54,'n21',33),(57,'n21',36),(60,'n21',39),(63,'n21',42),(66,'n21',45),(69,'n21',48),(72,'n21',51)]
# current Phase96 records (new_nested_records)
ph96=json.load(open(root/'phase96/pod_e_entropy/PHASE96_RESULTS.json'))
cur={int(str(k).lstrip('n')):float(v) for k,v in ph96['new_nested_records'].items()}
cl0=json.load(open(root/'phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json'))['closure']
for _z in cl0: cur[int(_z['n'])]=float(_z['R_new'])
# B' closure values (Phase96 05_nested_closure)
cl=json.load(open(root/'phase96/pod_e_entropy/members/c7-e-w1/outputs/05_nested_closure.json'))['closure']
R_Bprime={int(z['n']):float(z['R_new']) for z in cl}
# prepare evaluator per Bn
class EvalB:
 def __init__(self,Bn):
  c=cand_by_n[Bn]; self.Bn=Bn; self.c=c; self.Aold=c['A']; self.Bold=c['B']; self.jold=c['j']; self.nAold=int(self.Aold[1:]); self.nBold=Bn-self.nAold
  Btab=L96.build_B(self.Bold); Dp=Btab['D']; self.Dp=Dp; wraw=U1**Btab['wt']; self.p=wraw/wraw.sum(); self.p_raw=wraw/wraw.sum()
  ycol=np.mod(Dp[:,self.jold],7); self.groups=[]; self.wy=[]; self.wy_sum=[]
  for val in [0,1,6]:
   mask=(ycol==val); self.groups.append(Dp[mask].astype(np.int64)); self.wy.append(self.p[mask]); self.wy_sum.append(float(self.p[mask].sum()))
  # x cosets correspond y=1 -> +t_Aold, y=-1(6)-> -t_Aold
  xs=[A_cosets[self.Aold][0],A_cosets[self.Aold][1],A_cosets[self.Aold][2]]
  self.X=[xs[g][0].astype(np.int64) for g in range(3)]; self.wx=[xs[g][1] for g in range(3)]
  self.RB=R_Bprime.get(Bn,None)
  if self.RB is None: self.RB=float(L96.build_B(str(Bn))['R_phi'])
  self.scalar,R_A=scalar_table(self.Aold)
  self.Rfull=R_A
 def eval(self,v):
  v=np.asarray(v,dtype=np.int64)%7; vy=v[:self.nBold]; vx=v[self.nBold:]
  ptot=np.zeros(7)
  for g in range(3):
   if self.wy_sum[g]==0: continue
   cy=(self.groups[g]@vy)%7; hy=np.bincount(cy,weights=self.wy[g],minlength=7)
   cx=(self.X[g]@vx)%7; hx=np.bincount(cx,weights=self.wx[g],minlength=7)
   # cyclic convolution F7
   for a in range(7):
    if hy[a]==0: continue
    for b in range(7): ptot[(a+b)%7]+=hy[a]*hx[b]
  return float(self.RB+ptot@self.scalar),ptot
 print=None
results={}; t0=time.time()
for (nout,Aname,Bn) in targets:
 key=f"n{nout}_{Aname}_B{Bn}"; ev=time.time()
 if key in results: continue
 eb=EvalB(Bn); eb.scalar,_=scalar_table(Aname); ncoord=eb.Bn; curref=cur[nout]; print('\n=== TARGET',nout,'A',Aname,'Bn',Bn,'coord',ncoord,'RB',eb.RB,'cur',curref,'sec build',round(time.time()-ev,1),flush=True)
 # coords
 coords=[]; best_coord=(1e9,-1,None)
 for j in range(ncoord):
  v=np.zeros(ncoord,dtype=np.int64); v[j]=1; val,pt=eb.eval(v); coords.append((val,j))
  if val<best_coord[0]: best_coord=(val,j,pt)
 coords.sort(); print(' best coord',best_coord[:2],'top5',[(round(a,10),j) for a,j in coords[:5]],'sec',round(time.time()-ev,2),flush=True)
 # deterministic pairwise with best and top coords; all c=1..6
 topidx=[j for _,j in coords[:6]]; best_pair=(best_coord[0],None,None)
 for j in topidx[:4]:
  for k in range(ncoord):
   if j==k: continue
   for c in [1,2,3,4,5,6]:
    v=np.zeros(ncoord,dtype=np.int64); v[j]=1; v[k]=c; val,pt=eb.eval(v)
    if val<best_pair[0]-1e-14: best_pair=(val,[j,k,c],pt)
 print(' pair best',best_pair[0],best_pair[1],'delta vs cur',best_pair[0]-curref,flush=True)
 # SA rank1 v from best coord + random starts, limited by parent size
 rng=np.random.default_rng(20261297+Bn); best=(best_pair[0],np.array([0]*ncoord,dtype=np.int64)); bestv=None
 if best_pair[1] is not None:
  v=np.zeros(ncoord,dtype=np.int64); v[best_pair[1][0]]=1; v[best_pair[1][1]]=best_pair[1][2]; bestv=v
 else:
  v=np.zeros(ncoord,dtype=np.int64); v[best_coord[1]]=1; bestv=v
 best=(best_pair[0],bestv)
 # also start from best coord
 v0=np.zeros(ncoord,dtype=np.int64); v0[best_coord[1]]=1; val0,_=eb.eval(v0)
 if val0<best[0]: best=(val0,v0)
 nevals=len(coords)+len(topidx[:4])*(ncoord-1)*6
 maxev=180 if Bn<=24 else (100 if Bn<=36 else (60 if Bn<=42 else (25 if Bn<=45 else 8)))
 for restart in range(3):
  curU=np.zeros(ncoord,dtype=np.int64)
  if restart==0: curU=best[1].copy()
  else:
   m=rng.integers(1,4); idx=rng.choice(ncoord,m,replace=False); curU[idx]=rng.integers(1,7,m)
  curv,_=eb.eval(curU); nevals+=1
  for st in range(maxev):
   if time.time()-ev>2.0: break
   v2=curU.copy(); typ=int(rng.integers(0,4))
   if typ==0:
    i=int(rng.integers(0,ncoord)); v2[i]=(v2[i]+int(rng.integers(1,7)))%7
   elif typ==1:
    i=int(rng.integers(0,ncoord)); v2[i]=int(rng.integers(1,7))
   elif typ==2:
    i=int(rng.integers(0,ncoord)); k=int(rng.integers(0,ncoord)); v2[i]=(v2[i]+int(rng.integers(1,7))*v2[k])%7
   else:
    i=int(rng.integers(0,ncoord)); v2[i]=0
   if not np.any(v2): continue
   val,_=eb.eval(v2); nevals+=1; temp=.00025*(1-st/maxev)+2e-5
   if val<curv or rng.random()<math.exp(-(val-curv)/temp): curU=v2; curv=val
   if val<best[0]-1e-14: best=(val,v2.copy()); print('  SA best',best[0],'delta',best[0]-curref,'sec',round(time.time()-ev,2),flush=True)
  if time.time()-ev>2.0: break
 print(' SA done best',best[0],'delta',best[0]-curref,'v',best[1].tolist(),'evals',nevals,'sec',round(time.time()-ev,2),flush=True)
 results[key]={'nout':nout,'A':Aname,'Bn':Bn,'B_R':eb.RB,'current_ref':curref,'best_coord':{'Rphi':best_coord[0],'j':best_coord[1]},'best_pair':{'Rphi':best_pair[0],'jkc':best_pair[1]},'best_Rphi':best[0],'best_v':best[1].tolist(),'delta':best[0]-curref,'genuine_lower':bool(best[0]<curref-1e-9),'evals':nevals,'seconds':round(time.time()-ev,2),'coords_top5':[(float(a),int(j)) for a,j in coords[:5]]}
 json.dump({'targets':results,'R21_min':float(R21.min()),'R12_min':float(R12.min()),'seconds':round(time.time()-t0,1)},open(OUT/'01_rank1_multi.json','w'),indent=2)
print('DONE sec',round(time.time()-t0,1),flush=True)
