#!/usr/bin/env python3
from pathlib import Path
import json,sys,time,itertools,math,functools
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
d=json.load(open(OUT/'01_K12_local.json')); K0=np.array(d['witness_K12'],dtype=np.int64); perm=d['perm_swaps']['best_R2_perm']; K=K0[:,perm]; perm=list(perm)
# import utilities by executing K12 script prefix before d=... not simple; copy small evald/MITM via import script? use runpy would run whole; copy from 01 via exec split
src=open(HERE/'01_K12_local.py').read(); prefix=src.split("# MITM D12")[0]
ns={'__file__':str(HERE/'01_K12_local.py')}; exec(prefix,ns); np=__import__('numpy'); D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64); U1=ns['U1']; evald=ns['evald']
# redefine MITM/hit quickly
def D12_MITM(K):
 K=np.array(K,dtype=np.int64)%7; SL=(D6arr@K[:,:6].T)%7; SR=(D6arr@K[:,6:].T)%7; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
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
 V=(coeff@K)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
D=D12_MITM(K); w=U1**np.sum(D!=0,axis=1); cur=evald(D,w,12); print('start swapped R2',cur['R2'],'Rphi',cur['R_phi'],'D',len(D),'hit',hit(K),flush=True)
out={'witness_K12_swapped':K.tolist(),'perm_from_original':perm,'D':len(D),'start':{k:cur[k] for k in ['R2','R_phi','R_J','R_full','Ea','C_full','target']},'steps':[]}
# greedy further swaps on K rows (equiv D perm reorder; K_new=K[:,p])
bestR2=(cur['R2'],K.tolist(),cur); bestPhi=(cur['R_phi'],K.tolist(),cur); evals=0
for step in range(6):
    b=(cur['R2'],None,None); bp=(cur['R_phi'],None,None)
    for a in range(12):
        for b2 in range(a+1,12):
            p=list(range(12)); p[a],p[b2]=p[b2],p[a]; K2=K[:,p]; D2=D[:,p]; rr=evald(D2,w,12); evals+=1
            if rr['R2']<b[0]-1e-14: b=(rr['R2'],K2,rr)
            if rr['R_phi']<bp[0]-1e-14: bp=(rr['R_phi'],K2,rr)
            if rr['R2']<bestR2[0]-1e-13: bestR2=(rr['R2'],K2.tolist(),rr)
            if rr['R_phi']<bestPhi[0]-1e-13: bestPhi=(rr['R_phi'],K2.tolist(),rr)
    if b[1] is None: break
    K=b[1]; cur=b[2]; print('swap step',step,'R2',cur['R2'],'Rphi',cur['R_phi'],flush=True)
out['steps']=evals; out['best_R2']={'value':bestR2[0],'K':bestR2[1],'Rphi':bestR2[2]['R_phi'],'D':bestR2[2]['Dsize'],**{k:bestR2[2][k] for k in ['R_J','R_full','Ea','C_full','target']}}; out['best_Rphi']={'value':bestPhi[0],'K':bestPhi[1],'R2':bestPhi[2]['R2'],'D':bestPhi[2]['Dsize'],**{k:bestPhi[2][k] for k in ['R_J','R_full']}}
# single-entry edits on cur/bestR2 K
Kuse=np.array(bestR2[1],dtype=np.int64); Duse=D12_MITM(Kuse); wuse=U1**np.sum(Duse!=0,axis=1); base=evald(Duse,wuse,12)
ed=[]; hitcnt=0
for i in range(4):
 for j in range(12):
  for val in range(7):
   if val==Kuse[i,j]: continue
   K2=Kuse.copy(); K2[i,j]=val
   # rank quick via trie rank
   if ns['T'].rank_mod(K2.tolist(),12)!=4: continue
   ok,bad=hit(K2)
   if not ok: continue
   hitcnt+=1; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2,12); ed.append({'edit':[i,j,val],'D':len(D2),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full']})
ed.sort(key=lambda z:z['R2']); out['edits_on_bestR2']={'tested':len(ed),'hitting':hitcnt,'best_R2':ed[0] if ed else None,'top_R2':ed[:5]}; ed.sort(key=lambda z:z['R_phi']); out['edits_on_bestR2']['best_Rphi']=ed[0] if ed else None
print('edits',out['edits_on_bestR2'],flush=True)
# verify best witness hit/rank
br=np.array(bestR2[1],dtype=np.int64); print('bestR2 witness hit',hit(br),'rank',ns['T'].rank_mod(br.tolist(),12),flush=True); out['best_R2']['hitting']=hit(br); out['best_R2']['rank']=ns['T'].rank_mod(br.tolist(),12)
json.dump(out,open(OUT/'02_K12_refine.json','w'),indent=2); print('DONE',flush=True)
