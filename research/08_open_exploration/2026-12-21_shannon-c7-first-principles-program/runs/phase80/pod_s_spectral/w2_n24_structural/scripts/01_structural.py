#!/usr/bin/env python3
r"""Phase80 n24 D23163 FULL-KERNEL MITM order + direct structural edits; no D slicing."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=24):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
# MITM n24 split12+12
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); D12i=D12.astype(np.int16)
NEG=np.zeros(7**8,dtype=np.int32); tt=np.arange(7**8,dtype=np.int64); pl=1
for _ in range(8): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
print('tables ready',len(D12),flush=True)
def DM24(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D12),dtype=np.int64); SR=np.zeros(len(D12),dtype=np.int64)
 for r in K:
  # D12i int16 @ int64? use int16 row for speed
  SL=SL*7+((D12i@r[:12].astype(np.int16))%7); SR=SR*7+((D12i@r[12:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR].astype(np.int64); pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,24),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D12[o[li]].astype(np.int64),D12[ri].astype(np.int64)],axis=1)
# hitting full n24 in chunks float32; co8 table uint8
co8=np.array(list(itertools.product(range(7),repeat=8)),dtype=np.uint8)
def hit24(K):
 Kf=np.asarray(K,dtype=np.float32); n=len(co8); chunk=400000; bad=0
 for st in range(0,n,chunk):
  V=np.rint(co8[st:st+chunk].astype(np.float32)@Kf).astype(np.int16)%7
  ok=np.any((V==3)|(V==4),axis=1)
  if st==0: ok[0]=True
  bad+=int(np.sum(~ok))
 return bad==0,bad
# K24 baseline
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K=np.zeros((8,24),dtype=np.int64); K[:7,:21]=K21; K[7,21:]=[1,2,3]
t0=time.time(); D=DM24(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),24)
print('BASE D',len(D),'rank',rank,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],'DMsec',round(time.time()-t0,1),flush=True)
tt=time.time(); okh,badh=hit24(K); print('baseline hit',okh,badh,'hitting sec',round(time.time()-tt,1),flush=True)
out={'K24_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all5764800':bool(okh),'hitting_bad':badh}
BUDGET=105.0; rng=np.random.default_rng(20261280)
# order search: 276 swaps + random20 + anneal40
cache={tuple(range(24)):base}
def evp(p):
 p=tuple(int(x) for x in p)
 if p not in cache: cache[p]=ev(D[:,p],w)
 return cache[p]
best=(base['Rphi'],tuple(range(24)),base); bestR2=(base['R2'],tuple(range(24)),base); bestRJ=(base['RJ'],tuple(range(24)),base)
for a in range(24):
 for b in range(a+1,24):
  p=list(range(24)); p[a],p[b]=p[b],p[a]; rr=evp(p)
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('SWAP BEST',best[0],p,flush=True)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
print('276 swaps done',len(cache),'best',best[0],'bestR2',bestR2[0],'sec',round(time.time()-t0,1),flush=True)
for _ in range(20):
 if time.time()-t0>BUDGET*0.35: break
 p=rng.permutation(24).tolist(); rr=evp(p)
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('RAND BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
perm=list(best[1]); bval=best[0]; aev=0
for st in range(40):
 if time.time()-t0>BUDGET*0.42: break
 a,b=rng.choice(24,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=evp(p); aev+=1; temp=.0008*(1-st/40)+1e-5
 if rr['Rphi']<bval or rng.random()<math.exp(-(rr['Rphi']-bval)/temp): perm=p; bval=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ANNEAL BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
out['order_search']={'unique_evals':len(cache),'swaps':276,'random_perms':20,'anneal_evals':aev,'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']},'seconds':round(time.time()-t0,1)}
print('ORDER DONE',out['order_search'],flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# rref pivots/free current
A=K.copy()%P; piv=[]; r=0
for c in range(24):
 pp=None
 for i in range(r,8):
  if A[i,c]%P: pp=i; break
 if pp is None: continue
 A[[r,pp]]=A[[pp,r]]; inv=pow(int(A[r,c]),-1,P); A[r]=(A[r]*inv)%P
 for i in range(8):
  if i!=r and A[i,c]%P: A[i]=(A[i]-A[i,c]*A[r])%P
 r+=1; piv.append(c)
 if r==8: break
free=[j for j in range(24) if j not in set(piv)]; print('piv',piv,'free',free,flush=True); out['rref_pivots']=piv; out['free_cols']=free
# structural edit candidates: full MITM + rank + full hitting each
cands=[]
# single-entry free columns random samples
for _ in range(6):
 i=int(rng.integers(0,8)); j=int(rng.choice(free)); val=int(rng.integers(0,P));
 if val==K[i,j]: val=(val+1)%P
 K2=K.copy(); K2[i,j]=val; cands.append(('single_free',K2))
# upper-right couplings: first7 rows last3 cols (21:24) random Phi 7x3
for _ in range(7):
 Phi=rng.integers(0,P,size=(7,3)); K2=K.copy(); K2[:7,21:]=Phi; cands.append(('upper_right_coupling',K2))
# lower-left line-row: last row first21 entries random t
for _ in range(8):
 tv=rng.integers(0,P,size=21); K2=K.copy(); K2[7,:21]=tv; cands.append(('lower_left_line_shear',K2))
# row replacements/mixing
for _ in range(6):
 i=int(rng.integers(0,8)); K2=K.copy(); K2[i]=rng.integers(0,P,size=24); cands.append(('row_replacement',K2))
# two-entry random
for _ in range(5):
 K2=K.copy(); i=int(rng.integers(0,8)); j=int(rng.integers(0,24)); i2=int(rng.integers(0,8)); j2=int(rng.integers(0,24)); K2[i,j]=int(rng.integers(0,P)); K2[i2,j2]=int(rng.integers(0,P)); cands.append(('two_entry',K2))
print('candidates',len(cands),flush=True)
res=[]; tried=0; rankok=0; hitokc=0; te=time.time()
for nm,K2 in cands:
 if time.time()-t0>BUDGET: print('budget stop edits at',tried,flush=True); break
 tried+=1
 if T.rank_mod(K2.tolist(),24)!=8: continue
 rankok+=1
 D2=DM24(K2); ok2,bad2=hit24(K2)
 if not ok2: continue
 hitokc+=1; w2=U1**np.sum(D2!=0,axis=1); rr=ev(D2,w2); res.append({'kind':nm,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()})
 if rr['Rphi']<base['Rphi']-1e-10: print('EDIT IMPROVE?',nm,rr['Rphi'],D2.shape[0],flush=True)
 print('cand',tried,nm,'D',len(D2),'Rphi',rr['Rphi'],'sec',round(time.time()-te,1),flush=True)
res.sort(key=lambda z:z['Rphi']); out['structural_edits']={'tested':tried,'rank8':rankok,'hitting_full_ok':hitokc,'seconds':round(time.time()-te,1),'best_Rphi':res[0] if res else None,'top5':[{k:v for k,v in e.items() if k!='K_rows'} for e in res[:5]]}
print('EDITS DONE',tried,rankok,hitokc,'best',res[0]['Rphi'] if res else None,'sec',round(time.time()-te,1),flush=True)
# validate best order
Kb=K[:,list(best[1])]; Db=DM24(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit24(Kb); rankb=T.rank_mod(Kb.tolist(),24)
out['best_order_validated']={'perm':list(best[1]),'K_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all5764800':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
