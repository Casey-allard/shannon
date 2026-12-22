#!/usr/bin/env python3
r"""Phase83 n27 D84931 column replacement/shear ILS; full MITM split13+14, full hitting screen+verify."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=27):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
# precompute D13,D14
D13=np.array(list(itertools.product([0,1,6],repeat=13)),dtype=np.int8); D14=np.array(list(itertools.product([0,1,6],repeat=14)),dtype=np.int8); D13i=D13.astype(np.int16); D14i=D14.astype(np.int16)
print('tables D13,D14',len(D13),len(D14),flush=True)
def negcode(codes):
 t=codes.copy(); out=np.zeros(len(codes),dtype=np.int64); pl=1
 for _ in range(9): dg=t%7; out+=((7-dg)%7)*pl; t//=7; pl*=7
 return out
def DM27(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D13),dtype=np.int64); SR=np.zeros(len(D14),dtype=np.int64)
 for r in K: SL=SL*7+((D13i@r[:13].astype(np.int16))%7); SR=SR*7+((D14i@r[13:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=negcode(SR); pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,27),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D13[o[li]].astype(np.int64),D14[ri].astype(np.int64)],axis=1)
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
build=json.load(open(root/'phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json'))['n27_new']; K0=np.array(build['K_rows'],dtype=np.int64)
t0=time.time(); D0=DM27(K0); w0=U1**np.sum(D0!=0,axis=1); r0=ev(D0,w0); rank0=T.rank_mod(K0.tolist(),27)
print('BASE D',len(D0),'rank',rank0,'Rphi',r0['Rphi'],'R2',r0['R2'],'sec',round(time.time()-t0,1),flush=True)
# hitting helpers: screen sample 150k random nonzero coeffs; full chunk verify on demand
rng=np.random.default_rng(20261283)
SCREEN=rng.integers(0,7,size=(150000,9),dtype=np.int16); SCREEN[0]=1
def hit_screen(K):
 V=(SCREEN@K.astype(np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); return bool(ok.all()),int(np.sum(~ok))
def hit_full(K,prog=False):
 Kf=np.asarray(K,dtype=np.float32); n=7**9; chunk=1000000; bad=0
 for st in range(0,n,chunk):
  idx=np.arange(st,min(st+chunk,n),dtype=np.int64); co=np.empty((len(idx),9),dtype=np.int16); tmp=idx
  for q in range(8,-1,-1): co[:,q]=(tmp%7).astype(np.int16); tmp//=7
  V=np.rint(co.astype(np.float32)@Kf).astype(np.int16)%7; ok=np.any((V==3)|(V==4),axis=1)
  if st==0: ok[0]=True
  bad+=int(np.sum(~ok))
  if prog and st%5000000==0: print(' hitprog',st,'bad',bad,flush=True)
 return bad==0,bad
tt=time.time(); okb,badb=hit_full(K0); print('baseline FULL hit',okb,badb,'sec',round(time.time()-tt,1),flush=True)
out={'K27_identity_rows':K0.tolist(),'base':{k:r0[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank0,'Z':float(w0.sum()),'hitting_all40353606':bool(okb),'hitting_bad':badb}
BUDGET=100.0; cur=K0.copy(); curval=r0['Rphi']; archive=[]; evaln=0; rankok=0; screenpass=0; fullhitpass=0; rejected_screen=0; rejected_full=0; kinds={}; kinds_gen={}; te=time.time(); temp0=.001
while time.time()-t0<BUDGET:
 typ=str(rng.choice(['col_random','col_sparse','col_shear','n6_block_random','block_three','coupled'])); K2=cur.copy(); desc=typ
 if typ=='col_random':
  j=int(rng.integers(0,27)); K2[:,j]=rng.integers(0,P,size=9); desc=f'col_random j={j}'
 elif typ=='col_sparse':
  j=int(rng.integers(0,27)); vec=np.zeros(9,dtype=np.int64); kk=int(rng.integers(1,4)); idx=rng.choice(9,kk,replace=False)
  for ii in idx: vec[int(ii)]=int(rng.integers(1,P))
  K2[:,j]=vec; desc=f'col_sparse j={j} k={kk}'
 elif typ=='col_shear':
  j,k=int(rng.integers(0,27)),int(rng.integers(0,27))
  if j==k: k=(k+1)%27
  c=int(rng.integers(1,P)); K2[:,j]=(K2[:,j]+c*K2[:,k])%P; desc=f'col_shear j={j} += {c}*k={k}'
 elif typ=='n6_block_random':
  j=int(rng.integers(21,27)); K2[:,j]=rng.integers(0,P,size=9); desc=f'n6block_col_random j={j}'
 elif typ=='block_three':
  cols=sorted(int(x) for x in rng.choice(np.arange(0,27),3,replace=False))
  for cc in cols: K2[:,cc]=rng.integers(0,P,size=9)
  desc=f'block_three {cols}'
 else:
  i=int(rng.integers(0,9)); K2[i]=(K2[i]+rng.integers(0,P,size=27))%P; desc=f'row_add i={i}'
 kinds_gen[typ]=kinds_gen.get(typ,0)+1
 if T.rank_mod(K2.tolist(),27)!=9: continue
 rankok+=1
 oks,bads=hit_screen(K2)
 if not oks: rejected_screen+=1; continue
 screenpass+=1
 okf,badf=hit_full(K2)
 if not okf: rejected_full+=1; continue
 fullhitpass+=1
 D2=DM27(K2); w2=U1**np.sum(D2!=0,axis=1); rr=ev(D2,w2); evaln+=1; kinds[typ]=kinds.get(typ,0)+1
 rec={'kind':desc,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()}; archive.append(rec)
 if rr['Rphi']<r0['Rphi']-1e-10: print('LOWER?',desc,rr['Rphi'],rr['D'],flush=True)
 temp=temp0*(1-(time.time()-t0)/BUDGET)+2e-5
 if rr['Rphi']<curval or rng.random()<math.exp(-(rr['Rphi']-curval)/temp): cur=K2; curval=rr['Rphi']
 print('PASS',evaln,'fullhit',fullhitpass,'kind',desc,'Rphi',round(rr['Rphi'],8),'D',rr['D'],'sec',round(time.time()-t0,1),flush=True)
 if evaln%10==0: cur=K0.copy(); curval=r0['Rphi']; json.dump({'archive':archive[:10],'evaln':evaln,'sec':round(time.time()-t0,1)},open(OUT/'checkpoint.json','w'),indent=2)
archive.sort(key=lambda z:z['Rphi']); lower=[z for z in archive if z['Rphi']<r0['Rphi']-1e-9]
out['ils']={'generated':sum(kinds_gen.values()),'rank9_pass':rankok,'screen_pass':screenpass,'screen_rejected':rejected_screen,'fullhit_pass':fullhitpass,'fullhit_rejected':rejected_full,'fully_evaluated':evaln,'kinds_generated':kinds_gen,'kinds_passed':kinds,'seconds':round(time.time()-t0,1),'best_Rphi':archive[0] if archive else None,'top10':[{k:v for k,v in e.items() if k!='K_rows'} for e in archive[:10]],'lower_count':len(lower),'any_genuine_lower':len(lower)>0}
out['seconds_total']=round(time.time()-t0,1); out['base_hitting_full_sec']=round(tt-time.time()+tt,1) if False else None
json.dump(out,open(OUT/'01_ils_summary.json','w'),indent=2); json.dump(archive[:20],open(OUT/'02_archive_top.json','w'),indent=2); print('DONE evaln',evaln,'rankok',rankok,'screenpass',screenpass,'fullhit',fullhitpass,'best',archive[0]['Rphi'] if archive else None,'LOWER',len(lower),'sec',out['seconds_total'],flush=True)
