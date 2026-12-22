#!/usr/bin/env python3
r"""Assess whether negative type cycles (esp type0 self-loop) are realized along actual trie paths."""
import itertools,json,math,sys,time
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
def D12_MITM(K):
 K=np.array(K,dtype=np.int64)%P; D6=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64); SL=(D6@K[:,:6].T)%P; SR=(D6@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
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
 for q,(i,j) in enumerate(pairs): D[q,:6]=D6[i]; D[q,6:]=D6[j]
 return D
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
n6min=[[0,0,0,1,2,3],[3,1,2,0,0,1]]; n9phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; n9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D6min=kern(n6min,6); D9phi=kern(n9phi,9); D9best=kern(n9best,9)
w46=json.load(open(root/'phase46/pod_s_spectral/w2_K9_mut_shears/outputs/02_verified_negative.json')); w45=json.load(open(root/'phase45/pod_s_spectral/w2_more_shears/outputs/03_final_witnesses.json'))
K12_D149=[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]
K12p=np.array(w45['best_R2']['K12_rows'],dtype=np.int64); K12n=np.array(w46['verified_negative_R2']['K12_rows'],dtype=np.int64)
def D15_shear(K12,s):
 D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); syn=np.zeros(len(D12box),dtype=np.int64)
 for r in K12: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
 oi=np.argsort(syn,kind='stable'); ss=syn[oi]; bd=np.searchsorted(ss,np.arange(P**4+1)); S=[D12box[oi[bd[c]:bd[c+1]]] for c in range(P**4)]; v=np.array([1,1,6],dtype=np.int64); d3=[np.zeros((1,3),dtype=np.int64),v[None,:],((-v)%P)[None,:]]; base=np.concatenate([S[0],np.zeros((len(S[0]),3),dtype=np.int64)],axis=1); cn=0;cp=0
 for d in s: cn=cn*P+((-d)%P)
 for d in s: cp=cp*P+d
 A1=S[cn];A2=S[cp]
 return np.concatenate([base,np.concatenate([A1,np.tile(d3[1],(len(A1),1))],axis=1),np.concatenate([A2,np.tile(d3[2],(len(A2),1))],axis=1)],axis=0)
def prod(*Ds):
 out=Ds[0]
 for B in Ds[1:]: out=np.array([np.concatenate([a,b]) for a in out for b in B],dtype=np.int64)
 return out
Ds={'n6_Rphimin':D6min,'n9_bestRphi':D9phi,'n9_bestR2':D9best,'n12_D149_edit':D12_MITM(K12_D149),'n12_D171_primary':D12_MITM(K12p),'n12_D171_negativeR2':D12_MITM(K12n),'n15_product':prod(D6min,D9phi),'n15_negRphi_s5203':D15_shear(K12n,[5,2,0,3]),'n15_negR2_s0002':D15_shear(K12n,[0,0,0,2]),'n18_n9phi_squared':prod(D9phi,D9phi),'n18_n9best_squared':prod(D9best,D9best),'n18_n6min_cubed':prod(D6min,D6min,D6min)}
def phi(C): return T.phi(round(float(C),11))
def raw_to_prob(v): return np.array([v[2],v[0],v[1]],dtype=float)/max(v.sum(),1e-300)
type0=(0.0,0.0,1.0); results={}
for nm,D in Ds.items():
 n=D.shape[1]; W=U1**np.sum(D!=0,axis=1); Z=float(W.sum()); levels=[]
 for i in range(n):
  groups=defaultdict(lambda: np.zeros(3,dtype=float))
  for row,w in zip(D,W):
   raw=int(row[i]); idx=0 if raw==0 else (1 if raw==1 else 2); pref=tuple(int(x) for x in row[:i]); groups[pref][idx]+=w
  nodes={}
  for pref,vals in groups.items():
   probs=raw_to_prob(vals); C=float(np.sum(probs*probs)); Pnz=1-probs[1]; h=phi(C)-Pnz*LN; t=tuple(round(float(x),12) for x in sorted(probs)); nodes[pref]={'mass':float(vals.sum())/Z,'h':h,'type':t,'C':C,'Pnz':Pnz}
  levels.append(nodes)
 # actual paths per leaf
 path_sums=[]; minps=(1e9,None); maxps=(-1e9,None); negpaths=0; type0_counts=np.zeros(n,dtype=int); maxrun=0; run_examples=[]; selfloops=[]
 for row,w in zip(D,W):
  p=0.0; types=[]; hs=[]
  for i in range(n):
   pref=tuple(int(x) for x in row[:i]); nd=levels[i][pref]; types.append(nd['type']); hs.append(nd['h']); p+=nd['h']
   if nd['type']==type0: type0_counts[i]+=1
  path_sums.append((p,float(w)/Z,row.tolist(),types)); 
  if p<minps[0]: minps=(p,row.tolist())
  if p>maxps[0]: maxps=(p,row.tolist())
  if p<=0: negpaths+=1
  run=0
  for i,t in enumerate(types):
   if t==type0:
    run+=1
    if i+1<n and run>=2: selfloops.append((i,run,tuple(int(x) for x in row[:i+1]),levels[i][tuple(int(x) for x in row[:i])]['mass']))
    maxrun=max(maxrun,run)
   else: run=0
  if maxrun>=2 and len(run_examples)<3: run_examples.append((row.tolist(),types,maxrun))
 # expected Rphi path weighted
 Rphi=sum(p*mass for p,mass,row,types in path_sums)
 results[nm]={'n':n,'D':len(D),'Rphi_path_weighted':Rphi,'path_h_min':minps[0],'path_h_min_row':minps[1],'path_h_max':maxps[0],'n_negative_path_h':negpaths,'type0_counts_by_depth':type0_counts.tolist(),'max_consecutive_type0_run':maxrun,'type0_selfloop_examples':selfloops[:5],'n_type0_selfloops':len(selfloops)}
 print(nm,'Rphi',Rphi,'path h min',minps[0],'negpaths',negpaths,'type0 maxrun',maxrun,'counts',type0_counts.tolist(),flush=True)
out={'results':results,'note':'type0=(0,0,1) h=-LN=-0.58886260576168. Negative cycle mean -0.58886 is self-loop on type0 in observed type graph; assess actual path runs above. Actual Rphi all positive; path h_min etc.'}
json.dump(out,open(OUT/'02_realizability.json','w'),indent=2); print('DONE',flush=True)
