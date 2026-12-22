#!/usr/bin/env python3
import itertools,math,json,os
from collections import defaultdict
import numpy as np
P=7;n=18;u=1/(2*math.cos(math.pi/7)); ln=math.log
def rank_mod(K):
 M=[row[:] for row in K]; rank=0
 for c in range(len(M[0])):
  q=next((r for r in range(rank,len(M)) if M[r][c]%P),None)
  if q is None: continue
  M[rank],M[q]=M[q],M[rank]; inv=pow(M[rank][c],-1,P); M[rank]=[(x*inv)%P for x in M[rank]]
  for r in range(len(M)):
   if r!=rank and M[r][c]%P:
    f=M[r][c]; M[r]=[(M[r][j]-f*M[rank][j])%P for j in range(len(M[0]))]
  rank+=1
 return rank
def phi(C):
 if C>=1-1e-15:return 0.0
 best=1e9
 for mm in range(1,8):
  for k in range(1,mm):
   if C<1.0/mm-1e-12: continue
   d2=(C-1.0/mm)*mm/(k*(mm-k))
   if d2< -1e-14: continue
   dl=math.sqrt(max(d2,0.0)); a=1.0/mm-k*dl/mm; b=a+dl
   if a< -1e-12: continue
   a=max(a,0.0); H=-k*(b*math.log(b) if b>0 else 0)-(mm-k)*(a*math.log(a) if a>0 else 0)
   if H<best: best=H
 return best
def evalK(K):
 rk=rank_mod(K); Karr=np.array(K,dtype=np.int16); total=P**6; bad=0; good=0
 for start in range(0,total,200000):
  idx=np.arange(start,min(start+200000,total),dtype=np.int64); coeff=np.zeros((len(idx),6),dtype=np.int16); z=idx.copy()
  for j in range(6): coeff[:,j]=z%P; z//=P
  words=(coeff@Karr)%P; hits=((words==3)|(words==4)).any(axis=1)
  if start==0: hits[0]=True
  bad+=int((~hits).sum()); good+=int(hits.sum())-(1 if start==0 else 0)
 right=defaultdict(list)
 for dr in itertools.product((-1,0,1),repeat=9):
  syn=tuple(sum(K[r][9+i]*dr[i] for i in range(9))%P for r in range(6))
  right[syn].append((dr,sum(1 for x in dr if x)))
 D=[]
 for dl in itertools.product((-1,1,0),repeat=9):
  synL=tuple(sum(K[r][i]*dl[i] for i in range(9))%P for r in range(6))
  tgt=tuple((-x)%P for x in synL)
  for dr,wr in right.get(tgt,[]): D.append(dl+dr)
 weights=[u**sum(1 for x in d if x) for d in D]; Z=sum(weights)
 Ea=sum(w*sum(1 for x in d if x) for d,w in zip(D,weights))/Z; target=Ea*ln(1/u); Cfull=sum((w/Z)**2 for w in weights)
 EC=[];Ephi=[];Eneg=[]
 for i in range(n):
  groups=defaultdict(lambda: defaultdict(float))
  for d,w in zip(D,weights): groups[d[:i]][d[i]]+=w/Z
  ec=0;en=0;ep=0
  for pref,mp in groups.items():
   mass=sum(mp.values()); C=sum((v/mass)**2 for v in mp.values()); ec+=mass*C; en+=mass*(-ln(C)); ep+=mass*phi(C)
  EC.append(ec);Eneg.append(en);Ephi.append(ep)
 return {"K":K,"rank":rk,"hitting_nonzero":good,"hitting_bad":bad,"D_size":len(D),"Z":Z,"Ea":Ea,"target":target,"C_full":Cfull,"R2":sum(Eneg)-target,"R_J":sum(-ln(c) for c in EC)-target,"R_phi":sum(Ephi)-target,"R_full":-ln(Cfull)-target}
b="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase69/pod_e_entropy/members/c7-e-w2/outputs/"
states={}
for f in ["w0_state.json","w8_state.json"]:
 p=b+f
 if os.path.exists(p):
  d=json.load(open(p)); states[f]=d.get("best",{}).get("K")
out={"candidates":{}}
for f,K in states.items():
 out["candidates"][f]={"reported_Rphi":0.8267750061929218 if f.startswith("w0") else 0.8264314925980574,"eval":evalK(K)}
try:
 d8=json.load(open(b+"w8_state.json")); out["w8_best"]={k:d8.get("best",{}).get(k) for k in ("K","pivots","rank","hit_bad","D","Z","E_a","target","C_full","R_phi","R2","R_J","R_full")}
except Exception as e: out["w8_best_err"]=str(e)
print(json.dumps(out,indent=2))
