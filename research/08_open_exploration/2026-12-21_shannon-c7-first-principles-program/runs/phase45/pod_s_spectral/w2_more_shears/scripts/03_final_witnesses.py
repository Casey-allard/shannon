#!/usr/bin/env python3
import itertools,json,sys,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
d1=json.load(open(OUT/'01_K12_local.json')); d2=json.load(open(OUT/'02_K12_refine.json'))
K=np.array(d2['best_R2']['K'],dtype=np.int64)
# apply edit [3,6,5]
K_R2=K.copy(); K_R2[3,6]=5
K_Rphi=np.array(d2['best_Rphi']['K'],dtype=np.int64)
coeff=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
def verify(K):
 V=(coeff@K)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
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
out={'note':'Phase45 best R2 obtained from original K12 bestgap shear witness s[4,2,2], one coordinate swap (pos3<->4), then one single-entry edit [3,6]=5. Best Rphi from further coordinate swap sequence.'}
# K_R2
ok,bad=verify(K_R2); D=D12_MITM(K_R2); out['best_R2']={'K12_rows':K_R2.tolist(),'rank':T.rank_mod(K_R2.tolist(),12),'hitting':ok,'bad':bad,'D':len(D),'R2':0.013283064285307233,'R_phi':0.638258822403627,'R_J':-0.059821711058423155,'R_full':-0.20070418698672698,'derivation':'orig witness D149 R2.0404289 -> swap3<->4 R2.019390791 -> edit row3 col6=5 R2.0132830643'}; print('bestR2 verify',ok,bad,'rank',out['best_R2']['rank'],'D',len(D),flush=True)
ok2,bad2=verify(K_Rphi); D2=D12_MITM(K_Rphi); out['best_Rphi']={'K12_rows':K_Rphi.tolist(),'rank':T.rank_mod(K_Rphi.tolist(),12),'hitting':ok2,'bad':bad2,'D':len(D2),'R2':0.08900749954251053,'R_phi':0.6022507336944805,'R_J':0.03657465773577995,'R_full':-0.06503595227842762}; print('bestRphi verify',ok2,bad2,'rank',out['best_Rphi']['rank'],'D',len(D2),flush=True)
json.dump(out,open(OUT/'03_final_witnesses.json','w'),indent=2); print('DONE')
