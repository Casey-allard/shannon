#!/usr/bin/env python3
r"""Phase65 n15 independent order/edit/shear search around n12new⊕line record."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def prod(A,B):
 return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
# MITM general n15 kernel split 7+8
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int64)
D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int64)
def D15_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D7),dtype=np.int64); SR=np.zeros(len(D8),dtype=np.int64)
 for r in K:
  SL=SL*P+((D7@r[:7])%P); SR=SR*P+((D8@r[7:])%P)
 by={}
 for i,c in enumerate(SL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(SR.tolist()):
  # decode c 5 digits base7 and negate
  t=c; ds=[0]*5
  for q in range(4,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(5): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),15),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:7]=D7[i]; D[q,7:]=D8[j]
 return D
coeff=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64); coeff=coeff[np.any(coeff!=0,axis=1)]
def hit(K):
 V=(coeff@(np.asarray(K,dtype=np.int64)%P))%P; ok=np.any((V==3)|(V==4),axis=1); return bool(np.all(ok)),int(np.sum(~ok))
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K=np.zeros((5,15),dtype=np.int64); K[:4,:12]=K12; K[4,12:]=[1,2,3]
D=prod(kern(K12,12),kern([[1,2,3]],3)); w=U1**np.sum(D!=0,axis=1); base=evald(D,w,15); rank=T.rank_mod(K.tolist(),15); ok,bad=hit(K)
print('BASE rank',rank,'hit',ok,'bad',bad,'D',len(D),'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],flush=True)
out={'K15_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_bad':bad}
t0=time.time(); rng=np.random.default_rng(20261265); BUDGET=75.0
# order interleaving/random/swap/anneal
cache={}
def ev(perm):
 p=tuple(int(x) for x in perm)
 if p in cache: return cache[p]
 rr=evald(D[:,p],w,15); cache[p]=rr; return rr
best=(base['Rphi'],tuple(range(15)),base); bestR2=(base['R2'],tuple(range(15)),base); bestRJ=(base['RJ'],tuple(range(15)),base)
def interleave(na,nb):
 labels=[0]*na+[1]*nb; rng.shuffle(labels); ia=ib=0; perm=[]
 for lab in labels:
  if lab==0: perm.append(ia); ia+=1
  else: perm.append(na+ib); ib+=1
 return perm
idiffs=[]
for _ in range(10):
 p=interleave(12,3); rr=ev(p); idiffs.append((rr['Rphi']-base['Rphi'],rr['R2']-base['R2']))
# all105 swaps
for a in range(15):
 for b in range(a+1,15):
  p=list(range(15)); p[a],p[b]=p[b],p[a]; rr=ev(p)
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
print('interleave maxdiff',max(abs(x[0]) for x in idiffs),max(abs(x[1]) for x in idiffs),'swaps done best',best[0],bestR2[0],flush=True)
# random perms 600 and annealing 2500
for _ in range(600):
 p=rng.permutation(15).tolist(); rr=ev(p)
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
perm=list(range(15)); cur=base['Rphi']; aev=0
for st in range(2500):
 a,b=rng.choice(15,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=ev(p); aev+=1
 temp=.004*(1-st/2500)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
print('order search evals',len(cache),'bestRphi',best[0],'perm',best[1],'bestR2',bestR2[0],'sec',round(time.time()-t0,1),flush=True)
out['order_search']={'interleave_maxdiff_Rphi':max(abs(x[0]) for x in idiffs),'interleave_maxdiff_R2':max(abs(x[1]) for x in idiffs),'swaps_evals':105,'random_perms':600,'anneal_evals':aev,'unique_evals':len(cache),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']},'seconds':round(time.time()-t0,1)}
# lower-left shear invariance: row5=(t|L) random t; coupling rows with line row
ll=[]
for _ in range(3):
 tvec=rng.integers(0,P,size=12); K2=K.copy(); K2[4,:12]=tvec; D2=D15_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,15); ok2,bad2=hit(K2); ll.append({'t':tvec.tolist(),'D':len(D2),'Rphi':rr['Rphi'],'R2':rr['R2'],'hitting':ok2,'bad':bad2,'rank':T.rank_mod(K2.tolist(),15)})
out['lower_left_shear_invariance']=ll; print('lower-left tests',ll,flush=True)
# local edits using MITM; single entries all450
edits=[]; hitc=0; rankok=0; te=time.time()
for i in range(5):
 for j in range(15):
  for val in range(P):
   if val==K[i,j]: continue
   K2=K.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),15)!=5: continue
   rankok+=1; ok2,bad2=hit(K2)
   if not ok2: continue
   hitc+=1; D2=D15_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,15); edits.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'K_rows':K2.tolist()})
print('single edits done rankok',rankok,'hit',hitc,'sec',round(time.time()-te,1),flush=True)
edits.sort(key=lambda z:z['Rphi']); out['single_edits']={'rank_ok':rankok,'hitting_tested':hitc,'seconds':round(time.time()-te,1),'best_Rphi':edits[0] if edits else None,'top10':[{k:v for k,v in e.items() if k!='K_rows'} for e in edits[:10]]}
json.dump(out,open(OUT/'01_n15_deep.json','w'),indent=2)
# two-entry random edits sample60
te=time.time(); two=[]; hit2=0; rank2=0
for _ in range(60):
 i,j=int(rng.integers(0,5)),int(rng.integers(0,15)); i2,j2=int(rng.integers(0,5)),int(rng.integers(0,15))
 if (i,j)==(i2,j2): continue
 K2=K.copy(); K2[i,j]=int(rng.integers(0,P)); K2[i2,j2]=int(rng.integers(0,P))
 if T.rank_mod(K2.tolist(),15)!=5: continue
 rank2+=1; ok2,bad2=hit(K2)
 if not ok2: continue
 hit2+=1; D2=D15_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,15); two.append({'edits':[[i,j,int(K2[i,j])],[i2,j2,int(K2[i2,j2])]],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2']})
two.sort(key=lambda z:z['Rphi']); out['two_entry_random']={'sampled':60,'rankok':rank2,'hitting':hit2,'seconds':round(time.time()-te,1),'best_Rphi':two[0] if two else None,'top5':two[:5]}
print('two entry done',out['two_entry_random'],flush=True)
# row replacements random40
te=time.time(); rows=[]; hitr=0
for _ in range(40):
 i=int(rng.integers(0,5)); K2=K.copy(); K2[i]=rng.integers(0,P,size=15)
 if T.rank_mod(K2.tolist(),15)!=5: continue
 ok2,bad2=hit(K2)
 if not ok2: continue
 hitr+=1; D2=D15_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,15); rows.append({'row':i,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'K_rows':K2.tolist()})
rows.sort(key=lambda z:z['Rphi']); out['row_replacements_random']={'sampled':40,'hitting':hitr,'seconds':round(time.time()-te,1),'best_Rphi':rows[0] if rows else None,'top3':[{k:v for k,v in e.items() if k!='K_rows'} for e in rows[:3]]}
print('rows done',out['row_replacements_random'],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_n15_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
