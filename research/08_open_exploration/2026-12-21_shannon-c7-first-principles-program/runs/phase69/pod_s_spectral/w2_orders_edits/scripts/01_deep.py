#!/usr/bin/env python3
r"""Phase69 order/local edits/shears on FINAL n15 D563 and n18 D1689 records."""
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
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
# MITM n15 split7+8
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int64); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int64)
def D15_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D7),dtype=np.int64); SR=np.zeros(len(D8),dtype=np.int64)
 for r in K: SL=SL*P+((D7@r[:7])%P); SR=SR*P+((D8@r[7:])%P)
 by={}
 for i,c in enumerate(SL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(SR.tolist()):
  t=c; ds=[0]*5
  for q in range(4,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(5): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),15),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:7]=D7[i]; D[q,7:]=D8[j]
 return D
# MITM n18 split9+9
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
co5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64); co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int64)
def hit5(K):
 V=(co5@(np.asarray(K,dtype=np.int64)%P))%P; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
def hit6(K):
 V=(co6@(np.asarray(K,dtype=np.int64)%P))%P; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
K15=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,6,0,0,1,0,0],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,0,0,0,0,5,0,0,4,0,1],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0]],dtype=np.int64)
K18=np.zeros((6,18),dtype=np.int64); K18[:5,:15]=K15; K18[5,15:]=[1,2,3]
Dline=kern([[1,2,3]],3); D15=prod(D15_MITM(K15),np.zeros((0,0))) if False else D15_MITM(K15); w15=U1**np.sum(D15!=0,axis=1); r15=evald(D15,w15,15)
D15_expect=prod(D15_MITM(K15),np.zeros((0,0),dtype=np.int64)) if False else D15
D18=prod(D15,Dline); w18=U1**np.sum(D18!=0,axis=1); r18=evald(D18,w18,18)
print('BASE n15 D',len(D15),'Rphi',r15['Rphi'],'R2',r15['R2'],'n18 D',len(D18),'Rphi',r18['Rphi'],'R2',r18['R2'],flush=True)
out={'K15_rows':K15.tolist(),'K18_rows':K18.tolist(),'base_n15':{k:r15[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'base_n18':{k:r18[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
t0=time.time(); rng=np.random.default_rng(20261267); BUDGET=80.0
# verify D18_MITM baseline speed
tt=time.time(); D18m=D18_MITM(K18); print('D18 MITM baseline size',len(D18m),'sec',round(time.time()-tt,2),flush=True)
# order searches n15
def order_search(nm,D,w,base,n,randN,annealN):
 cache={}
 def ev(p):
  p=tuple(int(x) for x in p)
  if p not in cache: cache[p]=evald(D[:,p],w,n)
  return cache[p]
 best=(base['Rphi'],tuple(range(n)),base); bestR2=(base['R2'],tuple(range(n)),base); bestRJ=(base['RJ'],tuple(range(n)),base); diffs=[]
 for _ in range(8):
  labels=list(range(n)); # interleave blocks: for n15 first12+3? general random distinct labels no; do for n15 12+3, n18 15+3
  break
 if nm=='n15': na,nb=12,3
 else: na,nb=15,3
 for _ in range(8):
  labs=[0]*na+[1]*nb; rng.shuffle(labs); ia=ib=0; p=[]
  for lab in labs:
   if lab==0: p.append(ia); ia+=1
   else: p.append(na+ib); ib+=1
  rr=ev(p); diffs.append((rr['Rphi']-base['Rphi'],rr['R2']-base['R2']))
 for a in range(n):
  for b in range(a+1,n):
   p=list(range(n)); p[a],p[b]=p[b],p[a]; rr=ev(p)
   if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
   if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
   if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 for _ in range(randN):
  if time.time()-t0>BUDGET*0.6: break
  p=rng.permutation(n).tolist(); rr=ev(p)
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 perm=list(range(n)); cur=base['Rphi']; aev=0
 for st in range(annealN):
  if time.time()-t0>BUDGET*0.55: break
  a,b=rng.choice(n,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=ev(p); aev+=1
  temp=.003*(1-st/annealN)+1e-5
  if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 print('ORDER',nm,'unique',len(cache),'swaps',n*(n-1)//2,'rand',randN,'anneal',aev,'bestRphi',best[0],best[1],'bestR2',bestR2[0],bestR2[1],'interleave_max',max(abs(x[0]) for x in diffs),flush=True)
 return {'unique_evals':len(cache),'swaps':n*(n-1)//2,'random_perms':randN,'anneal_evals':aev,'interleave_maxdiff_Rphi':max(abs(x[0]) for x in diffs),'interleave_maxdiff_R2':max(abs(x[1]) for x in diffs),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']}}
out['order_n15']=order_search('n15',D15,w15,r15,15,500,1800); out['order_n18']=order_search('n18',D18,w18,r18,18,150,600)
print('orders done sec',round(time.time()-t0,1),flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# n15 local edits
te=time.time(); ed=[]; hitc=0; rankok=0
for i in range(5):
 for j in range(15):
  for val in range(P):
   if val==K15[i,j]: continue
   K2=K15.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),15)!=5: continue
   rankok+=1; ok,bad=hit5(K2)
   if not ok: continue
   hitc+=1; D2=D15_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,15); ed.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()})
ed.sort(key=lambda z:z['Rphi']); out['n15_single_edits']={'rankok':rankok,'hitting':hitc,'seconds':round(time.time()-te,1),'best_Rphi':ed[0] if ed else None,'top8':[{k:v for k,v in e.items() if k!='K_rows'} for e in ed[:8]]}; print('n15 edits done',rankok,hitc,ed[0]['Rphi'] if ed else None,'sec',round(time.time()-te,1),flush=True)
# n18 local single-entry random sample and twists
te=time.time(); e18=[]; hit18=0; rank18=0; tried=0
# prioritize random entries including last rows
entries=[(i,j) for i in range(6) for j in range(18)]
rng.shuffle(entries); entries=entries[:36]
for i,j in entries:
 if time.time()-te>18: break
 val=int(rng.integers(0,P));
 if val==K18[i,j]: val=(val+1)%P
 K2=K18.copy(); K2[i,j]=val; tried+=1
 if T.rank_mod(K2.tolist(),18)!=6: continue
 rank18+=1; ok,bad=hit6(K2)
 if not ok: continue
 hit18+=1; D2=D18_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,18); e18.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()})
e18.sort(key=lambda z:z['Rphi']); out['n18_single_edits_sample']={'tried':tried,'rankok':rank18,'hitting':hit18,'seconds':round(time.time()-te,1),'best_Rphi':e18[0] if e18 else None,'top5':[{k:v for k,v in e.items() if k!='K_rows'} for e in e18[:5]]}; print('n18 edits done',tried,rank18,hit18,'best',e18[0]['Rphi'] if e18 else None,'sec',round(time.time()-te,1),flush=True)
# n18 upper twists: rows first5 append Phi_i (5x3), row6 L3; random20
te=time.time(); tw=[]; hitw=0
for tr in range(20):
 Phi=rng.integers(0,P,size=(5,3)); K2=np.zeros((6,18),dtype=np.int64); K2[:5,:15]=K15; K2[:5,15:]=Phi; K2[5,15:]=[1,2,3]
 if T.rank_mod(K2.tolist(),18)!=6: continue
 ok,bad=hit6(K2)
 if not ok: continue
 hitw+=1; D2=D18_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,18); tw.append({'Phi':Phi.tolist(),'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2']})
tw.sort(key=lambda z:z['Rphi']); out['n18_upper_twists_random']={'sampled':20,'hitting':hitw,'seconds':round(time.time()-te,1),'best_Rphi':tw[0] if tw else None,'top5':tw[:5]}; print('n18 twists',hitw,tw[0] if tw else None,'sec',round(time.time()-te,1),flush=True)
# lower-left line row t|L random5
te=time.time(); ll=[]
for _ in range(5):
 tvec=rng.integers(0,P,size=15); K2=K18.copy(); K2[5,:15]=tvec; ok,bad=hit6(K2)
 if not ok: continue
 D2=D18_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,18); ll.append({'D':len(D2),'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'hitting':ok,'bad':bad})
out['n18_lower_left_samples']={'samples':ll,'seconds':round(time.time()-te,1)}; print('lowerleft',ll,flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
