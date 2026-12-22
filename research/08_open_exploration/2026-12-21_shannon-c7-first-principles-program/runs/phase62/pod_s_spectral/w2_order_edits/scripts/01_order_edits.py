#!/usr/bin/env python3
r"""Phase62 independent exact order DP + local edits around new n12 D153 record .5590882802896164."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n=12):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC,'Ephi':Ephi,'Eneg':Eneg}
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
def D12_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=(D6arr@K[:,:6].T)%P; SR=(D6arr@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
 for i,c in enumerate(cL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(cR.tolist()):
  t=c; ds=[0]*4
  for q in range(3,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(4): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),12),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:6]=D6arr[i]; D[q,6:]=D6arr[j]
 return D
coeff=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
def hit(K):
 V=(coeff@(np.asarray(K,dtype=np.int64)%P))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
K=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
D=D12_MITM(K); w=U1**np.sum(D!=0,axis=1); base=evald(D,w); rank=T.rank_mod(K.tolist(),12); ok,bad=hit(K)
print('BASE rank',rank,'hit',ok,'bad',bad,'D',len(D),'Rphi',base['Rphi'],'R2',base['R2'],flush=True)
out={'K_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_bad':bad,'target_Rphi':.5590882802896164}
t0=time.time(); rng=np.random.default_rng(20261262)
# independent exact subset DP for min Rphi / R2 / RJ
nd=len(D); n=12; ww=w/w.sum(); full=(1<<n)-1; nm=1<<n; tdp=time.time(); fphi=np.full((nm,n),np.nan); fneg=np.full((nm,n),np.nan); fJ=np.full((nm,n),np.nan); pc={}
def phi_cache(C):
 key=round(float(C),12); v=pc.get(key)
 if v is None: v=phic(key); pc[key]=v
 return v
for mask in range(nm):
 if mask==full: continue
 coords=[i for i in range(n) if (mask>>i)&1]; keys=np.zeros(nd,dtype=np.int64)
 for c in coords: keys=keys*7+D[:,c]
 uq,inv=np.unique(keys,return_inverse=True); ng=len(uq); gm=np.bincount(inv,weights=ww,minlength=ng)
 for j in range(n):
  if (mask>>j)&1: continue
  sym=np.bincount(inv*7+D[:,j],weights=ww,minlength=ng*7).reshape(ng,7); C=np.sum(sym*sym,axis=1)/(gm*gm); EC=float(np.sum(gm*C))
  fneg[mask,j]=float(np.sum(gm*(-np.log(C)))); fJ[mask,j]=-math.log(EC); fphi[mask,j]=float(np.sum(gm*np.array([phi_cache(c) for c in C])))
def dp(costs):
 INF=1e100; dpv=np.full(nm,INF); par=[None]*nm; dpv[0]=0.0
 for mask in range(nm):
  if not np.isfinite(dpv[mask]): continue
  for j in range(n):
   if (mask>>j)&1: continue
   nv=mask|(1<<j); v=dpv[mask]+costs[mask,j]
   if v<dpv[nv]: dpv[nv]=v; par[nv]=(mask,j)
 perm=[]; mv=full
 while mv:
  pm,j=par[mv]; perm.append(j); mv=pm
 return float(dpv[full]),perm[::-1]
dres={}
for nmc,costs,obj in [('min_sumEphi',fphi,'Rphi'),('min_sumEneg',fneg,'R2'),('min_sumEJ',fJ,'RJ')]:
 val,perm=dp(costs); rr=evald(D[:,perm],w); dres[nmc]={'dp_value':val,'order':perm,'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'EC':rr['EC']}
 print('DP',nmc,'order',perm,'Rphi',rr['Rphi'],'R2',rr['R2'],'RJ',rr['RJ'],flush=True)
out['independent_exact_order_dp']=dres; out['dp_seconds']=round(time.time()-tdp,2); json.dump(out,open(OUT/'01_dp_edits.json','w'),indent=2)
# sign flip
Ds=D.copy(); Ds[:,0]=(-Ds[:,0])%P; rsg=evald(Ds,w); out['sign_flip_col0']={'Rphi':rsg['Rphi'],'R2':rsg['R2'],'Rphi_diff':rsg['Rphi']-base['Rphi'],'R2_diff':rsg['R2']-base['R2']}; print('signflip',out['sign_flip_col0'],flush=True)
# exhaustive66 swaps + random/anneal
cache={}
def ev(perm):
 p=tuple(int(x) for x in perm)
 if p in cache: return cache[p]
 rr=evald(D[:,p],w); cache[p]=rr; return rr
best=(base['Rphi'],tuple(range(12)),base); bestR2=(base['R2'],tuple(range(12)),base); bestRJ=(base['RJ'],tuple(range(12)),base); swaps=0
for a in range(12):
 for b in range(a+1,12):
  p=list(range(12)); p[a],p[b]=p[b],p[a]; rr=ev(p); swaps+=1
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
out['single_swaps_66']={'evals':swaps,'best_Rphi':{'value':best[0],'perm':list(best[1])},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']}}
print('66 done bestRphi',best[0],'bestR2',bestR2[0],'bestRJ',bestRJ[0],flush=True)
# random perms + greedy/anneal quick
bestrand=(base['Rphi'],tuple(range(12))); randn=0
for _ in range(1200):
 p=rng.permutation(12).tolist(); rr=ev(p); randn+=1
 if rr['Rphi']<bestrand[0]-1e-14: bestrand=(rr['Rphi'],tuple(p))
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
out['random_perms']={'evals':randn,'best_Rphi':bestrand[0],'best_perm':list(bestrand[1])}
# annealing from identity
perm=list(range(12)); cur=base['Rphi']; anneal_ev=0
for st in range(2500):
 a,b=rng.choice(12,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=ev(p); anneal_ev+=1
 temp=.004*(1-st/2500)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
out['anneal']={'evals':anneal_ev,'best_Rphi':best[0],'best_perm':list(best[1])}
print('order search done evals',swaps+randn+anneal_ev,'bestRphi',best[0],flush=True)
# local single-entry edits
edits=[]; hitc=0; rankok=0; ted=time.time()
for i in range(4):
 for j in range(12):
  for val in range(P):
   if val==K[i,j]: continue
   K2=K.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),12)!=4: continue
   rankok+=1; ok2,bad2=hit(K2)
   if not ok2: continue
   hitc+=1; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); edits.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'K_rows':K2.tolist()})
print('edits done rankok',rankok,'hit',hitc,'sec',round(time.time()-ted,2),flush=True)
edits.sort(key=lambda z:z['Rphi']); out['single_edits']={'rank_ok':rankok,'hitting_tested':hitc,'seconds':round(time.time()-ted,2),'best_Rphi':edits[0] if edits else None,'top8':[{k:v for k,v in e.items() if k!='K_rows'} for e in edits[:8]]}
json.dump(out,open(OUT/'01_dp_edits.json','w'),indent=2)
# optimize order for top up to5 edits via DP if promising; compute DP function for arbitrary D/w
def order_dp_for(K2):
 D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); ww2=w2/w2.sum(); nd2=len(D2); f=np.full((nm,n),np.nan); pc2={}
 def phi2(C):
  key=round(float(C),12); v=pc2.get(key)
  if v is None: v=phic(key); pc2[key]=v
  return v
 for mask in range(nm):
  if mask==full: continue
  coords=[i for i in range(n) if (mask>>i)&1]; keys=np.zeros(nd2,dtype=np.int64)
  for c in coords: keys=keys*7+D2[:,c]
  uq,inv=np.unique(keys,return_inverse=True); ng=len(uq); gm=np.bincount(inv,weights=ww2,minlength=ng)
  for j in range(n):
   if (mask>>j)&1: continue
   sym=np.bincount(inv*7+D2[:,j],weights=ww2,minlength=ng*7).reshape(ng,7); C=np.sum(sym*sym,axis=1)/(gm*gm); f[mask,j]=float(np.sum(gm*np.array([phi2(c) for c in C])))
 val,perm=dp(f); rr=evald(D2[:,perm],w2); return D2,w2,rr,perm
editopt=[]
for e in edits[:5]:
 D2,w2,rr,perm=order_dp_for(np.array(e['K_rows'],dtype=np.int64)); editopt.append({'edit':e['edit'],'baseorder_Rphi':e['Rphi'],'bestorder_Rphi':rr['Rphi'],'bestorder_perm':perm,'bestorder_R2':rr['R2'],'bestorder_RJ':rr['RJ'],'bestorder_D':rr['D'],'K_rows':e['K_rows']}); print('editopt',e['edit'],'base',e['Rphi'],'bestorder',rr['Rphi'],flush=True)
out['edit_order_dp_top5']=editopt; json.dump(out,open(OUT/'01_dp_edits.json','w'),indent=2)
# greedy multi-edit from best single edit (base order) up to3 steps
Kcur=np.array(edits[0]['K_rows'],dtype=np.int64) if edits else K.copy(); Dcur=D12_MITM(Kcur); wcur=U1**np.sum(Dcur!=0,axis=1); rcur=evald(Dcur,wcur); traj=[]
for step in range(3):
 b=(rcur['Rphi'],None,None,None)
 for i in range(4):
  for j in range(12):
   for val in range(P):
    if val==Kcur[i,j]: continue
    K2=Kcur.copy(); K2[i,j]=val
    if T.rank_mod(K2.tolist(),12)!=4: continue
    ok2,bad2=hit(K2)
    if not ok2: continue
    D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2)
    if rr['Rphi']<b[0]-1e-14: b=(rr['Rphi'],K2,rr,(i,j,val))
 if b[1] is None: break
 Kcur=b[1]; rcur=b[2]; traj.append({'step':step,'edit':list(b[3]),'Rphi':rcur['Rphi'],'R2':rcur['R2'],'D':rcur['D']}); print('greedy',traj[-1],flush=True)
out['greedy_multi_edit_from_best_single']={'trajectory':traj,'best_K':Kcur.tolist(),'best_Rphi_baseorder':rcur['Rphi'],'best_R2':rcur['R2'],'D':len(Dcur)}
if traj:
 D2,w2,rr,perm=order_dp_for(Kcur); out['greedy_best_order_dp']={'Rphi':rr['Rphi'],'perm':perm,'R2':rr['R2'],'RJ':rr['RJ'],'D':rr['D']}; print('greedy orderDP',rr['Rphi'],perm,flush=True)
# row replacement random sample: replace one row by random dense/sparse row, keep other3, check
rowtrials=0; rowbest=(1e9,None,None)
for _ in range(250):
 i=int(rng.integers(0,4)); K2=K.copy(); K2[i]=rng.integers(0,P,size=12)
 if T.rank_mod(K2.tolist(),12)!=4: continue
 ok2,bad2=hit(K2)
 if not ok2: continue
 D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); rowtrials+=1
 if rr['Rphi']<rowbest[0]: rowbest=(rr['Rphi'],K2.tolist(),rr)
out['row_replacement_random']={'hitting_tested':rowtrials,'best_Rphi':rowbest[0],'best_R2':rowbest[2]['R2'] if rowbest[2] else None,'D':rowbest[2]['D'] if rowbest[2] else None,'best_K':rowbest[1]}
print('row replacement tested',rowtrials,'best',rowbest[0],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_dp_edits.json','w'),indent=2); print('DONE Rphi best',best[0],'editsbest',edits[0]['Rphi'] if edits else None,'sec',out['seconds_total'],flush=True)
