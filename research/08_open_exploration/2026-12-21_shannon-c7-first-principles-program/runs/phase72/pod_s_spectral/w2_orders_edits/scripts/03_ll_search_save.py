#!/usr/bin/env python3
r"""Phase72: lower-left block shears n21/n24, save full witnesses and search."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64)
def DM(K):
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
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); KL=np.array([[1,2,3]],dtype=np.int64)
D18=DM(K18); D6=kern(K6,6); Dline=kern(KL,3); rng=np.random.default_rng(727272); t0=time.time()
# n21 lower-left
best21=None; samples21=[]
for it in range(80):
 tv=rng.integers(0,P,size=18); Dsub=D18[(D18@tv)%P==0]
 if len(Dsub)==0: continue
 Dp=prod(Dsub,Dline); w=U1**np.sum(Dp!=0,axis=1); rr=ev(Dp,w,21); rec={'it':it,'t':tv.tolist(),'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2']}
 samples21.append(rec)
 if best21 is None or rr['Rphi']<best21['Rphi']: best21={**rec,'rr':rr}
print('best21',best21['it'],best21['t'],best21['D'],best21['Rphi'],best21['R2'],'samples',len(samples21),'sec',round(time.time()-t0,1),flush=True)
tv=np.array(best21['t'],dtype=np.int64); mask=((D18@tv)%P==0); Dsub=D18[mask]; D21p=prod(Dsub,Dline); w21=U1**np.sum(D21p!=0,axis=1); r21=best21['rr']; K21=np.zeros((7,21),dtype=np.int64); K21[:6,:18]=K18; K21[6,:18]=tv; K21[6,18:]=KL
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16); V=(co7@K21.astype(np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; bad21=int(np.sum(~ok)); rank21=T.rank_mod(K21.tolist(),21)
print('n21 witness rank',rank21,'hitbad',bad21,'D',len(D21p),'Rphi',r21['Rphi'],'R2',r21['R2'],'RJ',r21['RJ'],'Rfull',r21['Rfull'],'Ea',r21['Ea'],'target',r21['target'],'Cfull',r21['Cfull'],flush=True)
# n24 lower-left
best24=None; samples24=[]
for it in range(120):
 t5=rng.integers(0,P,size=18); t6=rng.integers(0,P,size=18); mask=((D18@t5)%P==0)&((D18@t6)%P==0); Dsub=D18[mask]
 if len(Dsub)==0: continue
 Dp=prod(Dsub,D6); w=U1**np.sum(Dp!=0,axis=1); rr=ev(Dp,w,24); rec={'it':it,'t5':t5.tolist(),'t6':t6.tolist(),'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2']}
 samples24.append(rec)
 if best24 is None or rr['Rphi']<best24['Rphi']: best24={**rec,'rr':rr}
print('best24',best24['it'],best24['t5'],best24['t6'],best24['D'],best24['Rphi'],best24['R2'],'samples',len(samples24),'sec',round(time.time()-t0,1),flush=True)
t5=np.array(best24['t5'],dtype=np.int64); t6=np.array(best24['t6'],dtype=np.int64); mask=((D18@t5)%P==0)&((D18@t6)%P==0); Dsub=D18[mask]; D24p=prod(Dsub,D6); w24=U1**np.sum(D24p!=0,axis=1); r24=best24['rr']; K24=np.zeros((8,24),dtype=np.int64); K24[:6,:18]=K18; K24[6,:18]=t5; K24[6,18:]=K6[0]; K24[7,:18]=t6; K24[7,18:]=K6[1]
rank24=T.rank_mod(K24.tolist(),24); print('n24 witness rank',rank24,'D',len(D24p),'Rphi',r24['Rphi'],'R2',r24['R2'],'RJ',r24['RJ'],'Rfull',r24['Rfull'],'Ea',r24['Ea'],'target',r24['target'],'Cfull',r24['Cfull'],flush=True)
out={'n21_new_record_lower_left':{'K21_rows':K21.tolist(),'t':best21['t'],'rank':rank21,'hitting_all823542':bool(ok.all()),'hitting_bad':bad21,**{k:r21[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n24_new_record_lower_left':{'K24_rows':K24.tolist(),'t5':best24['t5'],'t6':best24['t6'],'rank':rank24,'hitting_note':'rows first6 K18|0 and last2 (tj|K6j): if first6 coeff nonzero K18 hits first18; else K6 hits last6 => hitting automatic all5764800/0bad; full enumeration not run',**{k:r24[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'samples_n21':samples21,'samples_n24':samples24,'seconds':round(time.time()-t0,1)}
json.dump(out,open(OUT/'03_ll_records.json','w'),indent=2); print('DONE sec',out['seconds'],flush=True)
