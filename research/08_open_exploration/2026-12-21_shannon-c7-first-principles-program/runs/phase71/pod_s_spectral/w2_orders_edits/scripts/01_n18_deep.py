#!/usr/bin/env python3
r"""Phase71 n18 D2069 order/local edit/perturbation search."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n=18):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64)
def D18_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*P+((D9box@r[:9])%P); SR=SR*P+((D9box@r[9:])%P)
 by={}
 for i,c in enumerate(SL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(SR.tolist()):
  t=c; ds=[0]*6
  for q in range(5,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(6): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),18),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:9]=D9box[i]; D[q,9:]=D9box[j]
 return D
co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
def hit(K):
 V=(co6@(np.asarray(K,dtype=np.int16))%7); ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
D=D18_MITM(K); w=U1**np.sum(D!=0,axis=1); base=evald(D,w); rank=T.rank_mod(K.tolist(),18); ok,bad=hit(K)
print('BASE D',len(D),'rank',rank,'hit',ok,'bad',bad,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],flush=True)
out={'K18_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_bad':bad}
t0=time.time(); rng=np.random.default_rng(20261271); BUDGET=80.0
# sign flip test via D col0 sign
Ds=D.copy(); Ds[:,0]=(-Ds[:,0])%P; rsg=evald(Ds,w); out['sign_flip_col0']={'Rphi':rsg['Rphi'],'R2':rsg['R2'],'Rphi_diff':rsg['Rphi']-base['Rphi'],'R2_diff':rsg['R2']-base['R2']}; print('signflip',out['sign_flip_col0'],flush=True)
# order search
cache={}
def ev(perm):
 p=tuple(int(x) for x in perm)
 if p not in cache: cache[p]=evald(D[:,p],w,18)
 return cache[p]
best=(base['Rphi'],tuple(range(18)),base); bestR2=(base['R2'],tuple(range(18)),base); bestRJ=(base['RJ'],tuple(range(18)),base)
# 153 swaps
for a in range(18):
 for b in range(a+1,18):
  p=list(range(18)); p[a],p[b]=p[b],p[a]; rr=ev(p)
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('SWAP BEST',best[0],p,flush=True)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
print('swaps done',len(cache),'best',best[0],best[1],'sec',round(time.time()-t0,1),flush=True)
# random perms300
for _ in range(300):
 if time.time()-t0>BUDGET*0.45: break
 p=rng.permutation(18).tolist(); rr=ev(p)
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('RAND BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
# anneal1500 from best
perm=list(best[1]); cur=best[0]; aev=0
for st in range(1500):
 if time.time()-t0>BUDGET*0.60: break
 a,b=rng.choice(18,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=ev(p); aev+=1
 temp=.0025*(1-st/1500)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ANNEAL BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
out['order_search']={'unique_evals':len(cache),'swaps':153,'random_perms':300,'anneal_evals':aev,'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']},'seconds':round(time.time()-t0,1)}
print('ORDER DONE unique',len(cache),'bestRphi',best[0],best[1],'bestR2',bestR2[0],bestR2[1],'sec',round(time.time()-t0,1),flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# single-entry edits free columns (pivots [0,1,2,3,5,9], free other12)
pivots={0,1,2,3,5,9}; free=[j for j in range(18) if j not in pivots]; print('free',free,flush=True)
te=time.time(); edits=[]; rankok=0; hitc=0; tried=0
for i in range(6):
 for j in free:
  for val in range(P):
   if val==K[i,j]: continue
   tried+=1
   if time.time()-te>32: break
   K2=K.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),18)!=6: continue
   rankok+=1; ok2,bad2=hit(K2)
   if not ok2: continue
   hitc+=1; D2=D18_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); edits.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'K_rows':K2.tolist()})
  if time.time()-te>32: break
 if time.time()-te>32: break
edits.sort(key=lambda z:z['Rphi']); out['single_free_edits']={'tried':tried,'rank_ok':rankok,'hitting_tested':hitc,'seconds':round(time.time()-te,1),'best_Rphi':edits[0] if edits else None,'top10':[{k:v for k,v in e.items() if k!='K_rows'} for e in edits[:10]]}
print('edits done tried',tried,'rankok',rankok,'hit',hitc,'best',edits[0]['Rphi'] if edits else None,'sec',round(time.time()-te,1),flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# two-entry random60; row replacements30
te=time.time(); two=[]; hit2=0; rank2=0; tr2=0
for _ in range(60):
 if time.time()-te>12: break
 j1=int(rng.integers(0,18)); j2=int(rng.integers(0,18)); i1=int(rng.integers(0,6)); i2=int(rng.integers(0,6))
 if (i1,j1)==(i2,j2): continue
 tr2+=1; K2=K.copy(); K2[i1,j1]=int(rng.integers(0,P)); K2[i2,j2]=int(rng.integers(0,P))
 if T.rank_mod(K2.tolist(),18)!=6: continue
 rank2+=1; ok2,bad2=hit(K2)
 if not ok2: continue
 hit2+=1; D2=D18_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); two.append({'edits':[[i1,j1,int(K2[i1,j1])],[i2,j2,int(K2[i2,j2])]],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2']})
two.sort(key=lambda z:z['Rphi']); out['two_entry_random']={'tried':tr2,'rankok':rank2,'hitting':hit2,'seconds':round(time.time()-te,1),'best_Rphi':two[0] if two else None,'top5':two[:5]}
print('two done',out['two_entry_random'],flush=True)
te=time.time(); rows=[]; hitr=0; trr=0
for _ in range(30):
 trr+=1; i=int(rng.integers(0,6)); K2=K.copy(); K2[i]=rng.integers(0,P,size=18)
 if T.rank_mod(K2.tolist(),18)!=6: continue
 ok2,bad2=hit(K2)
 if not ok2: continue
 hitr+=1; D2=D18_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); rows.append({'row':i,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'K_rows':K2.tolist()})
rows.sort(key=lambda z:z['Rphi']); out['row_replacements_random']={'tried':trr,'hitting':hitr,'seconds':round(time.time()-te,1),'best_Rphi':rows[0] if rows else None,'top3':[{k:v for k,v in e.items() if k!='K_rows'} for e in rows[:3]]}
print('rows done',out['row_replacements_random'],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
