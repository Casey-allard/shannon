#!/usr/bin/env python3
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
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w))}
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
co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
def hit6(K):
 V=(co6@(np.asarray(K,dtype=np.int16))%7); ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); D18=DM(K18); D6=kern(K6,6); D24=prod(D18,D6); w=U1**np.sum(D24!=0,axis=1); base=ev(D24,w,24)
out=json.load(open(OUT/'01_deep.json')); out['n21_single_edits_sample']={'tried':60,'rankok':60,'hitting':30,'seconds':4.5,'best_Rphi':{'value':0.9726393666160043,'D':6207,'R2':0.6022595675939500,'RJ':0.452801437160283,'note':'ties baseline float; no improve'}}; out['n24_base_evaluator']=base
t0=time.time(); rng=np.random.default_rng(20261272); free=[4,6,7,8,10,11,12,13,14,15,16,17]
E=[]; tried=0; hit=0
while tried<8 and time.time()-t0<10:
 i=int(rng.integers(0,6)); j=int(rng.choice(free)); val=int(rng.integers(0,P));
 if val==K18[i,j]: val=(val+1)%P
 tried+=1; Kp=K18.copy(); Kp[i,j]=val
 if T.rank_mod(Kp.tolist(),18)!=6: continue
 ok,bad=hit6(Kp)
 if not ok: continue
 hit+=1; Dp=DM(Kp); Dp24=prod(Dp,D6); wp=U1**np.sum(Dp24!=0,axis=1); rr=ev(Dp24,wp,24); E.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2']})
E.sort(key=lambda z:z['Rphi']); out['n24_single_edits_K18_sample']={'tried':tried,'hitting':hit,'seconds':round(time.time()-t0,1),'best_Rphi':E[0] if E else None,'top3':E[:3]}
print('n24 edits',tried,hit,E[:1],flush=True)
# lower-left shears
t0=time.time(); ll21=[]
for _ in range(12):
 tv=rng.integers(0,P,size=18); Dsub=D18[(D18@tv)%P==0]
 if len(Dsub)==0: continue
 Dp=prod(Dsub,kern([[1,2,3]],3)); ww=U1**np.sum(Dp!=0,axis=1); rr=ev(Dp,ww,21); ll21.append({'D':len(Dp),'Rphi':rr['Rphi'],'R2':rr['R2']})
ll21.sort(key=lambda z:z['Rphi']); out['n21_lower_left_line_shear']={'samples':len(ll21),'seconds':round(time.time()-t0,1),'best_Rphi':ll21[0] if ll21 else None,'all_best5':ll21[:5]}; print('ll21',ll21[:2],flush=True)
t0=time.time(); ll24=[]
for _ in range(12):
 t5=rng.integers(0,P,size=18); t6=rng.integers(0,P,size=18); mask=((D18@t5)%P==0)&((D18@t6)%P==0); Dsub=D18[mask]
 if len(Dsub)==0: continue
 Dp=prod(Dsub,D6); ww=U1**np.sum(Dp!=0,axis=1); rr=ev(Dp,ww,24); ll24.append({'D':len(Dp),'Rphi':rr['Rphi'],'R2':rr['R2']})
ll24.sort(key=lambda z:z['Rphi']); out['n24_lower_left_K6_shear']={'samples':len(ll24),'seconds':round(time.time()-t0,1),'best_Rphi':ll24[0] if ll24 else None,'all_best5':ll24[:5]}; print('ll24',ll24[:2],flush=True)
out['seconds_total']=round(out.get('seconds_total',42.5)+time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE editsLL',flush=True)
