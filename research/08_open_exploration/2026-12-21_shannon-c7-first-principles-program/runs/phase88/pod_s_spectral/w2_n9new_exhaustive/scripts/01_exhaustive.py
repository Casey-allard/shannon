#!/usr/bin/env python3
r"""Phase88 exhaustive n9new D41 exact order DP + structural edit probes."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=9):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def DM9(K):
 # split4+5 MITM
 K=np.asarray(K,dtype=np.int64)%P; A=np.array(list(itertools.product([0,1,6],repeat=4)),dtype=np.int64); B=np.array(list(itertools.product([0,1,6],repeat=5)),dtype=np.int64)
 SA=np.zeros(len(A),dtype=np.int64); SB=np.zeros(len(B),dtype=np.int64)
 for r in K: SA=SA*7+((A@r[:4])%P); SB=SB*7+((B@r[4:])%P)
 by={}
 for i,c in enumerate(SA.tolist()): by.setdefault(c,[]).append(i)
 neg=np.zeros(7**3,dtype=np.int64)
 for c in range(7**3):
  t=c; ds=[0]*3
  for q in range(2,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(3): need=need*7+((-ds[q])%7)
  neg[c]=need
 rows=[]
 for j,c in enumerate(SB.tolist()):
  need=int(neg[c])
  for i in by.get(need,[]): rows.append(np.concatenate([A[i],B[j]]))
 return np.array(rows,dtype=np.int64) if rows else np.zeros((0,9),dtype=np.int64)
co3=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int16)
def hit9(K):
 V=(co3@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K=np.array([[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]],dtype=np.int64)
t0=time.time(); D=DM9(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),9); okh,badh=hit9(K)
print('BASE D',len(D),'rank',rank,'hitbad',badh,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],flush=True)
out={'K9_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all342':bool(okh),'hitting_bad':badh,'Z':float(w.sum())}
# exact order DP over all 9! orders
n=9; ww=w/w.sum(); full=(1<<n)-1; nm=1<<n; tdp=time.time(); fphi=np.full((nm,n),np.nan); fneg=np.full((nm,n),np.nan); fJ=np.full((nm,n),np.nan); pc={}
def phi2(C):
 key=round(float(C),12); v=pc.get(key)
 if v is None: v=phic(key); pc[key]=v
 return v
for mask in range(nm):
 if mask==full: continue
 coords=[i for i in range(n) if (mask>>i)&1]; keys=np.zeros(len(D),dtype=np.int64)
 for c in coords: keys=keys*7+D[:,c]
 uq,inv=np.unique(keys,return_inverse=True); ng=len(uq); gm=np.bincount(inv,weights=ww,minlength=ng)
 for j in range(n):
  if (mask>>j)&1: continue
  sym=np.bincount(inv*7+D[:,j],weights=ww,minlength=ng*7).reshape(ng,7); C=np.sum(sym*sym,axis=1)/(gm*gm); EC=float(np.sum(gm*C)); fneg[mask,j]=float(np.sum(gm*(-np.log(C)))); fJ[mask,j]=-math.log(EC); fphi[mask,j]=float(np.sum(gm*np.array([phi2(c) for c in C])))
def dp(costs):
 INF=1e100; dpv=np.full(nm,INF); par=[None]*nm; dpv[0]=0.0
 for mask in range(nm):
  if not np.isfinite(dpv[mask]): continue
  for j in range(n):
   if (mask>>j)&1: continue
   nv=mask|(1<<j); val=dpv[mask]+costs[mask,j]
   if val<dpv[nv]: dpv[nv]=val; par[nv]=(mask,j)
 perm=[]; mv=full
 while mv:
  pm,j=par[mv]; perm.append(j); mv=pm
 return float(dpv[full]),perm[::-1]
dres={}
for nmc,costs in [('min_sumEphi',fphi),('min_sumEneg',fneg),('min_sumEJ',fJ)]:
 val,perm=dp(costs); rr=ev(D[:,perm],w); dres[nmc]={'dp_value':val,'order':perm,'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'EC':rr['EC']}
 print('DP',nmc,perm,rr['Rphi'],rr['R2'],rr['RJ'],flush=True)
out['exact_order_dp_all9factorial']=dres; out['dp_seconds']=round(time.time()-tdp,2)
# empirical orders: all36 swaps, 100 random full9, SA100
BUDGET=60.0; rng=np.random.default_rng(20261287); archive=[]; counters={}; Dmin=len(D); Dmax=len(D)
def consider(cat,K2,use_Dperm=None):
 global Dmin,Dmax
 if time.time()-t0>BUDGET: return None
 counters.setdefault(cat,{'tried':0,'rank3':0,'hitting':0,'pass':0}); counters[cat]['tried']+=1
 if T.rank_mod(K2.tolist(),9)!=3: return None
 counters[cat]['rank3']+=1; ok,bad=hit9(K2)
 if not ok: return None
 counters[cat]['hitting']+=1
 if use_Dperm is not None:
  D2=D[:,use_Dperm]; w2=w
 else:
  D2=DM9(K2); w2=U1**np.sum(D2!=0,axis=1)
 rr=ev(D2,w2); counters[cat]['pass']+=1; Dmin=min(Dmin,rr['D']); Dmax=max(Dmax,rr['D'])
 rec={'cat':cat,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist(),'perm':use_Dperm}
 archive.append(rec)
 if rr['Rphi']<base['Rphi']-1e-12: print('LOWER?',cat,rr['Rphi'],rr['D'],flush=True)
 return rec
# all single-entry edits 162
for r in range(3):
 for c in range(9):
  for v in range(P):
   if v==K[r,c]: continue
   K2=K.copy(); K2[r,c]=v; consider('single_entry',K2)
# all column shears 432
for j in range(9):
 for k in range(9):
  if j==k: continue
  for c in range(1,P):
   K2=K.copy(); K2[:,j]=(K2[:,j]+c*K2[:,k])%P; consider('col_shear',K2)
# two-column ±1 combos
for j in range(9):
 others=[k for k in range(9) if k!=j]
 for k,l in itertools.combinations(others,2):
  for a in [1,6]:
   for b in [1,6]:
    K2=K.copy(); K2[:,j]=(a*K[:,k]+b*K[:,l])%P; consider('col_replace_2combo_pm1',K2)
# unit replacements27, scales45, all sign flips512
for j in range(9):
 for r in range(3):
  K2=K.copy(); K2[:,j]=0; K2[r,j]=1; consider('col_replace_unit',K2)
for j in range(9):
 for c in range(2,P):
  K2=K.copy(); K2[:,j]=(c*K2[:,j])%P; consider('col_scale',K2)
for signs in itertools.product([1,6],repeat=9):
 K2=(K*np.array(signs,dtype=np.int64)[None,:])%P; consider('all512_col_signs',K2)
# orders empirical
for a in range(9):
 for b in range(a+1,9):
  perm=list(range(9)); perm[a],perm[b]=perm[b],perm[a]; K2=K[:,perm]; consider('order_swap36',K2,use_Dperm=perm)
for _ in range(100):
 perm=rng.permutation(9).tolist(); K2=K[:,perm]; consider('order_random100',K2,use_Dperm=perm)
perm=list(range(9)); curperm=perm[:]; curval=base['Rphi']
for st in range(100):
 typ=int(rng.integers(0,3)); p=curperm[:]
 if typ==0:
  a,b=rng.choice(9,2,replace=False); p[a],p[b]=p[b],p[a]
 elif typ==1:
  a=int(rng.integers(0,9)); x=p.pop(a); b=int(rng.integers(0,9)); p.insert(b,x)
 else:
  a,b=sorted(rng.choice(9,2,replace=False)); p[a:b+1]=reversed(p[a:b+1])
 K2=K[:,p]; rr=consider('order_SA100',K2,use_Dperm=p)
 if rr is None: continue
 temp=.0008*(1-st/100)+1e-5
 if rr['Rphi']<curval or rng.random()<math.exp(-(rr['Rphi']-curval)/temp): curperm=p; curval=rr['Rphi']
archive.sort(key=lambda z:z['Rphi']); archR2=sorted(archive,key=lambda z:z['R2']); archRJ=sorted(archive,key=lambda z:z['RJ'])
out['structural_counts']=counters; out['evaluated_total']=len(archive); out['D_range']=[Dmin,Dmax]
out['best_Rphi']={k:v for k,v in archive[0].items() if k!='K_rows'}; out['best_Rphi_K_rows']=archive[0]['K_rows']
out['best_R2']={k:v for k,v in archR2[0].items() if k!='K_rows'}; out['best_RJ']={k:v for k,v in archRJ[0].items() if k!='K_rows'}
out['lower_count']=sum(1 for z in archive if z['Rphi']<base['Rphi']-1e-9)
# validate best
Kb=np.array(archive[0]['K_rows'],dtype=np.int64); Db=DM9(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit9(Kb); rankb=T.rank_mod(Kb.tolist(),9)
out['best_validated']={'K_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all342':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
newlow=rb['Rphi']<base['Rphi']-1e-9
out['propagation']={'genuine_lower':bool(newlow),'n30_n21D7721_plus_n9':.9468978101681191+rb['Rphi'],'current_n30_MplusC':1.3739239401246374,'current_n30_min_B2':1.3749699121019736,'delta_vs_MplusC_ref':rb['Rphi']-.42702612995651834,'note':'M+C baseline .9468978101681191+.42702612995651834=1.3739239401246374; any genuine lower lowers M+C byΔ; to beat B²1.3749699121019736 need M+C new<1.3749699121 i.e. Δ>.001046028976'}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_exhaustive.json','w'),indent=2); print('DONE sec',out['seconds_total'],'eval',len(archive),'best',archive[0]['cat'],archive[0]['Rphi'],'lower',out['lower_count'],'D range',out['D_range'],flush=True)
