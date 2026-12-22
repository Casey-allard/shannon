#!/usr/bin/env python3
r"""Phase90 exhaustive n9 Kopt A/B exact order DP + all single-column replacements/shears/edits/signs/gauges."""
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
  for i in by.get(int(neg[c]),[]): rows.append(np.concatenate([A[i],B[j]]))
 return np.array(rows,dtype=np.int64) if rows else np.zeros((0,9),dtype=np.int64)
co3=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int16)
def hit9(K):
 V=(co3@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
KA=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
KB=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
t0=time.time(); DA=DM9(KA); DB=DM9(KB); wA=U1**np.sum(DA!=0,axis=1); wB=U1**np.sum(DB!=0,axis=1); rA=ev(DA,wA); rB=ev(DB,wB)
print('BASE A D',len(DA),'rank',T.rank_mod(KA.tolist(),9),'Rphi',rA['Rphi'],'R2',rA['R2'],'B D',len(DB),'Rphi',rB['Rphi'],'R2',rB['R2'],flush=True)
out={'KA':{'K_rows':KA.tolist(),'D':len(DA),'Z':float(wA.sum()),'rank':T.rank_mod(KA.tolist(),9),'base':{k:rA[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'KB':{'K_rows':KB.tolist(),'D':len(DB),'Z':float(wB.sum()),'rank':T.rank_mod(KB.tolist(),9),'base':{k:rB[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}}
# exact order DP for A and B
def exact_dp(K,D,w):
 n=9; ww=w/w.sum(); full=(1<<n)-1; nm=1<<n; fphi=np.full((nm,n),np.nan); fneg=np.full((nm,n),np.nan); fJ=np.full((nm,n),np.nan); pc={}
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
  return perm[::-1]
 dres={}
 for nmc,costs in [('min_sumEphi',fphi),('min_sumEneg',fneg),('min_sumEJ',fJ)]:
  perm=dp(costs); rr=ev(D[:,perm],w); dres[nmc]={'order':perm,'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'EC':rr['EC']}
 return dres
out['exact_order_dp_A']=exact_dp(KA,DA,wA); out['exact_order_dp_B']=exact_dp(KB,DB,wB)
print('DP A',[(k,v['order'],v['Rphi'],v['R2']) for k,v in out['exact_order_dp_A'].items()],flush=True); print('DP B',[(k,v['order'],v['Rphi'],v['R2']) for k,v in out['exact_order_dp_B'].items()],flush=True)
# structural exhaustive on A and B
BUDGET=70.0; rng=np.random.default_rng(20261290); archive=[]; counters={}; Dmin=41; Dmax=41
def consider(cat,K2,use_Dperm=None):
 global Dmin,Dmax
 if time.time()-t0>BUDGET: return None
 counters.setdefault(cat,{'tried':0,'rank3':0,'hitting':0,'pass':0}); counters[cat]['tried']+=1
 if T.rank_mod(K2.tolist(),9)!=3: return None
 counters[cat]['rank3']+=1; ok,bad=hit9(K2)
 if not ok: return None
 counters[cat]['hitting']+=1
 if use_Dperm is not None: D2=use_Dperm[0][:,use_Dperm[1]]; w2=use_Dperm[2]
 else: D2=DM9(K2); w2=U1**np.sum(D2!=0,axis=1)
 rr=ev(D2,w2); counters[cat]['pass']+=1; Dmin=min(Dmin,rr['D']); Dmax=max(Dmax,rr['D'])
 rec={'cat':cat,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist(),'perm':use_Dperm[1] if use_Dperm else None}; archive.append(rec)
 if rr['Rphi']<rA['Rphi']-1e-12: print('LOWER?',cat,rr['Rphi'],rr['D'],flush=True)
 return rec
for label,K0,D0,w0 in [('A',KA,DA,wA),('B',KB,DB,wB)]:
 # all single-entry edits 162
 for r in range(3):
  for c in range(9):
   for v in range(P):
    if v==K0[r,c]: continue
    K2=K0.copy(); K2[r,c]=v; consider(f'{label}_single_entry',K2)
 # all column shears432
 for j in range(9):
  for k in range(9):
   if j==k: continue
   for c in range(1,P):
    K2=K0.copy(); K2[:,j]=(K2[:,j]+c*K2[:,k])%P; consider(f'{label}_col_shear',K2)
print('single/shear done',time.time()-t0,'archive',len(archive),flush=True)
# all single-column replacements any F7^3 vector for every j (3087 per matrix = 9*343)
for label,K0,D0,w0 in [('A',KA,DA,wA),('B',KB,DB,wB)]:
 for j in range(9):
  for vec in itertools.product(range(P),repeat=3):
   K2=K0.copy(); K2[:,j]=vec; consider(f'{label}_col_replace_allF7^3',K2)
print('all col replace done',time.time()-t0,'archive',len(archive),flush=True)
# 2combo ±1, unit/scales/signs only A to save (already exhaustive col replacements covers scalings/unit for both actually)
# all512 signs for A (B covered separately? all col replacements includes signs? signs change all cols not single; do A and B)
for label,K0,D0,w0 in [('A',KA,DA,wA),('B',KB,DB,wB)]:
 for signs in itertools.product([1,6],repeat=9):
  K2=(K0*np.array(signs,dtype=np.int64)[None,:])%P; consider(f'{label}_all512_signs',K2)
print('signs done',time.time()-t0,'archive',len(archive),flush=True)
# order empirical A: all36 swaps, random100, SA100; B maybe swaps36
for label,K0,D0,w0 in [('A',KA,DA,wA),('B',KB,DB,wB)]:
 for a in range(9):
  for b in range(a+1,9):
   perm=list(range(9)); perm[a],perm[b]=perm[b],perm[a]; K2=K0[:,perm]; consider(f'{label}_order_swap36',K2,use_Dperm=(D0,perm,w0))
print('orders swaps done',len(archive),'sec',round(time.time()-t0,1),flush=True)
for _ in range(100):
 perm=rng.permutation(9).tolist(); K2=KA[:,perm]; consider('A_order_random100',K2,use_Dperm=(DA,perm,wA))
perm=list(range(9)); curperm=perm[:]; curval=rA['Rphi']
for st in range(100):
 typ=int(rng.integers(0,3)); p=curperm[:]
 if typ==0:
  a,b=rng.choice(9,2,replace=False); p[a],p[b]=p[b],p[a]
 elif typ==1:
  a=int(rng.integers(0,9)); x=p.pop(a); b=int(rng.integers(0,9)); p.insert(b,x)
 else:
  a,b=sorted(rng.choice(9,2,replace=False)); p[a:b+1]=reversed(p[a:b+1])
 K2=KA[:,p]; rr=consider('A_order_SA100',K2,use_Dperm=(DA,p,wA))
 if rr is None: continue
 temp=.0008*(1-st/100)+1e-5
 if rr['Rphi']<curval or rng.random()<math.exp(-(rr['Rphi']-curval)/temp): curperm=p; curval=rr['Rphi']
# random rowGL gauges A/B verify invariance (20)
for label,K0,D0,w0 in [('A',KA,DA,wA),('B',KB,DB,wB)]:
 for _ in range(10):
  while True:
   G=rng.integers(0,P,size=(3,3))
   if T.rank_mod(G.tolist(),3)==3: break
  K2=(G@K0)%P; consider(f'{label}_rowGL_gauge',K2)
print('all done',len(archive),'sec',round(time.time()-t0,1),flush=True)
archive.sort(key=lambda z:z['Rphi']); archR2=sorted(archive,key=lambda z:z['R2']); archRJ=sorted(archive,key=lambda z:z['RJ'])
out['structural_counts']=counters; out['evaluated_total']=len(archive); out['D_range']=[Dmin,Dmax]
out['best_Rphi']={k:v for k,v in archive[0].items() if k!='K_rows'}; out['best_Rphi_K_rows']=archive[0]['K_rows']
out['best_R2']={k:v for k,v in archR2[0].items() if k!='K_rows'}; out['best_RJ']={k:v for k,v in archRJ[0].items() if k!='K_rows'}
out['lower_count']=sum(1 for z in archive if z['Rphi']<rA['Rphi']-1e-9)
# validate best
Kb=np.array(archive[0]['K_rows'],dtype=np.int64); Db=DM9(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit9(Kb); rankb=T.rank_mod(Kb.tolist(),9)
out['best_validated']={'K_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all342':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
newlow=rb['Rphi']<rA['Rphi']-1e-9
out['propagation']={'genuine_lower':bool(newlow),'n30_from_1.3658630973848302':1.3658630973848302-(rA['Rphi']-rb['Rphi']) if newlow else 1.3658630973848302,'n48_from_2.186011801045':2.186011801045-(rA['Rphi']-rb['Rphi']) if newlow else 2.186011801045,'n51_from_2.312760907553':2.312760907553-(rA['Rphi']-rb['Rphi']) if newlow else 2.312760907553,'note':'only if genuine lower'}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_exhaustive.json','w'),indent=2); print('DONE sec',out['seconds_total'],'eval',len(archive),'best',archive[0]['cat'],archive[0]['Rphi'],'lower',out['lower_count'],'D range',out['D_range'],flush=True)
