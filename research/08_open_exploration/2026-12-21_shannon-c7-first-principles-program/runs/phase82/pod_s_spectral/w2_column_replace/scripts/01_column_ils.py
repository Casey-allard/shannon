#!/usr/bin/env python3
r"""Phase82 n24 D23163 column replacements/random-gauge ILS; full MITM+full hitting every candidate."""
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
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); D12i=D12.astype(np.int16)
NEG=np.zeros(7**8,dtype=np.int32); tt=np.arange(7**8,dtype=np.int64); pl=1
for _ in range(8): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
co8=np.array(list(itertools.product(range(7),repeat=8)),dtype=np.uint8)
def DM24(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D12),dtype=np.int64); SR=np.zeros(len(D12),dtype=np.int64)
 for r in K: SL=SL*7+((D12i@r[:12].astype(np.int16))%7); SR=SR*7+((D12i@r[12:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR].astype(np.int64); pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,24),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D12[o[li]].astype(np.int64),D12[ri].astype(np.int64)],axis=1)
def hit24(K):
 Kf=np.asarray(K,dtype=np.float32); n=len(co8); chunk=700000; bad=0
 for st in range(0,n,chunk):
  V=np.rint(co8[st:st+chunk].astype(np.float32)@Kf).astype(np.int16)%7; ok=np.any((V==3)|(V==4),axis=1)
  if st==0: ok[0]=True
  bad+=int(np.sum(~ok))
 return bad==0,bad
def rref(K):
 A=np.asarray(K,dtype=np.int64)%P; rows,cols=A.shape; r=0; piv=[]
 for c in range(cols):
  pp=None
  for i in range(r,rows):
   if A[i,c]%P: pp=i; break
  if pp is None: continue
  A[[r,pp]]=A[[pp,r]]; inv=pow(int(A[r,c]),-1,P); A[r]=(A[r]*inv)%P
  for i in range(rows):
   if i!=r and A[i,c]%P: A[i]=(A[i]-A[i,c]*A[r])%P
  r+=1; piv.append(c)
  if r==rows: break
 return A,piv
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K=np.zeros((8,24),dtype=np.int64); K[:7,:21]=K21; K[7,21:]=[1,2,3]
t0=time.time(); D=DM24(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),24); okh,badh=hit24(K)
print('BASE D',len(D),'rank',rank,'hitbad',badh,'Rphi',base['Rphi'],'R2',base['R2'],'sec',round(time.time()-t0,1),flush=True)
out={'K24_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all5764800':bool(okh),'hitting_bad':badh,'rref_pivots':rref(K)[1]}
BUDGET=88.0; rng=np.random.default_rng(20261282)
# gauge invariance tests: random row GL8 and random sign flips
def rand_gl(n):
 while True:
  A=rng.integers(0,P,size=(n,n))
  if T.rank_mod(A.tolist(),P)!=n: return A
out['gauge_tests']={}
for nm,gl in [('rowGL',rand_gl(8))]:
 K2=(gl@K)%P; D2=DM24(K2); w2=U1**np.sum(D2!=0,axis=1); r2=ev(D2,w2); out['gauge_tests'][nm]={'D':len(D2),'Rphi':r2['Rphi'],'R2':r2['R2'],'diff_Rphi':r2['Rphi']-base['Rphi'],'rank':T.rank_mod(K2.tolist(),24)}
K2=K.copy(); signs=rng.choice([1,6],size=24); K2=(K2*signs[None,:])%P; D2=DM24(K2); w2=U1**np.sum(D2!=0,axis=1); r2=ev(D2,w2); out['gauge_tests']['col_signs']={'D':len(D2),'Rphi':r2['Rphi'],'R2':r2['R2'],'diff_Rphi':r2['Rphi']-base['Rphi'],'rank':T.rank_mod(K2.tolist(),24)}
print('gauge tests',{k:(v['diff_Rphi'],v['rank']) for k,v in out['gauge_tests'].items()},flush=True)
# ILS
cur=K.copy(); curval=base['Rphi']; archive=[]; evaluated=0; rankok=0; hitokc=0; kinds={}; te=time.time(); temp0=.0012
while time.time()-t0<BUDGET:
 # propose
 typ=[]; K2=cur.copy(); desc=''
 choices=['col_random','col_sparse','block_last3','block_three','col_shear']
 typ=str(rng.choice(choices)); desc=typ
 if typ=='col_random':
  j=int(rng.integers(0,24)); vec=rng.integers(0,P,size=8); K2[:,j]=vec; desc=f'col_random j={j}'
 elif typ=='col_sparse':
  j=int(rng.integers(0,24)); vec=np.zeros(8,dtype=np.int64); kk=int(rng.integers(1,4)); idx=rng.choice(8,kk,replace=False)
  for ii in idx: vec[int(ii)]=int(rng.integers(1,P))
  K2[:,j]=vec; desc=f'col_sparse j={j} k={kk}'
 elif typ=='block_last3':
  K2[:,21:24]=rng.integers(0,P,size=(8,3)); desc='block_last3 21:23'
 elif typ=='block_three':
  cols=sorted(int(x) for x in rng.choice(np.arange(0,21),3,replace=False))
  for cc in cols: K2[:,cc]=rng.integers(0,P,size=8)
  desc=f'block_three {cols}'
 else:
  j,k=int(rng.integers(0,24)),int(rng.integers(0,24))
  if j==k: k=(k+1)%24
  c=int(rng.integers(1,P)); K2[:,j]=(K2[:,j]+c*K2[:,k])%P; desc=f'col_shear j={j} += {c}*k={k}'
 # rank
 if T.rank_mod(K2.tolist(),24)!=8: continue
 rankok+=1
 D2=DM24(K2); ok2,bad2=hit24(K2)
 evaluated+=1
 if not ok2: continue
 hitokc+=1; w2=U1**np.sum(D2!=0,axis=1); rr=ev(D2,w2); kinds[typ]=kinds.get(typ,0)+1
 rec={'kind':desc,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()}; archive.append(rec)
 if rr['Rphi']<base['Rphi']-1e-10: print('LOWER?',rec['kind'],rr['Rphi'],rr['D'],flush=True)
 # accept SA
 temp=temp0*(1-(time.time()-t0)/BUDGET)+2e-5
 if rr['Rphi']<curval or rng.random()<math.exp(-(rr['Rphi']-curval)/temp): cur=K2; curval=rr['Rphi']
 # restart occasionally
 if evaluated%20==0: cur=K.copy(); curval=base['Rphi']
 print('cand',evaluated,'rankok',rankok,'hitok',hitokc,'kind',desc,'Rphi',round(rr['Rphi'],8),'D',rr['D'],'sec',round(time.time()-t0,1),flush=True)
archive.sort(key=lambda z:z['Rphi']); out['ils']={'evaluated_full_hitting':evaluated,'rank8_pass':rankok,'hitting_pass':hitokc,'kinds_passed':kinds,'seconds':round(time.time()-t0,1),'best_Rphi':archive[0] if archive else None,'top10':[{k:v for k,v in e.items() if k!='K_rows'} for e in archive[:10]],'n_candidates_archived':len(archive)}
# if any archive Rphi < baseline validate full (already full) and save top rows
json.dump({'out':out,'archive':archive[:20]},open(OUT/'01_ils.json','w'),indent=2)
# check any lower
lower=[z for z in archive if z['Rphi']<base['Rphi']-1e-9]
print('LOWER COUNT',len(lower),'best',archive[0]['Rphi'] if archive else None,'sec',round(time.time()-t0,1),flush=True)
out['any_genuine_lower']=len(lower)>0; out['best_archive']=archive[0] if archive else None; out['seconds_total']=round(time.time()-t0,1)
json.dump(out,open(OUT/'01_ils_summary.json','w'),indent=2); json.dump(archive[:20],open(OUT/'02_archive_top.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
