#!/usr/bin/env python3
import json,math,time
import numpy as np
P=7; u=1/(2*math.cos(math.pi/7)); LN=math.log(1/u)
K18=[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]
K6=[[1,0,3,4,6,2],[0,1,0,3,2,0]]
t21=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0]
t5=[6,1,2,4,5,6,2,0,1,5,0,3,5,5,1,4,0,4]; t6=[4,3,4,4,0,5,2,1,1,0,0,2,6,3,6,0,6,2]
K21=[r+[0,0,0] for r in K18]+[t21+[1,2,3]]
K24=[r+[0]*6 for r in K18]+[t5+[0,0,0,1,2,3],t6+[3,1,2,0,0,1]]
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
def brute(K,batch=200000):
 k=len(K); total=P**k; Karr=np.array(K,dtype=np.int16); bad=0; good=0
 for start in range(0,total,batch):
  idx=np.arange(start,min(start+batch,total),dtype=np.int64); coeff=np.zeros((len(idx),k),dtype=np.int16); z=idx.copy()
  for j in range(k): coeff[:,j]=z%P; z//=P
  words=(coeff@Karr)%P; hits=((words==3)|(words==4)).any(axis=1)
  if start==0: hits[0]=True
  bad+=int((~hits).sum()); good+=int(hits.sum())-(1 if start==0 else 0)
 return {"coeff_tuples":total,"nonzero":total-1,"good":good,"bad_nonzero":bad}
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
def eval_mitm(K):
 r=len(K); n=len(K[0]); mid=n//2
 contrib=[[[K[t][j]%P for t in range(r)],[(-K[t][j])%P for t in range(r)]] for j in range(n)]
 p7=[P**t for t in range(r)]
 right={}; t0=time.time()
 def enc(syn):
  s=0
  for t in range(r): s+=syn[t]*p7[t]
  return s
 def dfsR(pos, syn, code, wt):
  if pos==n:
   right.setdefault(enc(syn),[]).append((code,wt)); return
  c=contrib[pos]
  dfsR(pos+1,syn,code*3,wt)
  dfsR(pos+1,[(syn[t]+c[0][t])%P for t in range(r)],code*3+1,wt+1)
  dfsR(pos+1,[(syn[t]+c[1][t])%P for t in range(r)],code*3+2,wt+1)
 dfsR(mid,[0]*r,0,0); t1=time.time()
 D=[]; weights=[]
 def dfsL(pos,syn,vals,wt):
  if pos==mid:
   arr=right.get(enc([(-x)%P for x in syn]))
   if arr:
    for rc,rw in arr:
     dd=list(vals); c=rc; tail=[]
     for _ in range(n-mid):
      dig=c%3; c//=3; tail.append(dig-1)
     tail.reverse(); dd+=tail; D.append(dd); weights.append(wt+rw)
   return
  c=contrib[pos]
  dfsL(pos+1,syn,vals+[0],wt)
  dfsL(pos+1,[(syn[t]+c[0][t])%P for t in range(r)],vals+[1],wt+1)
  dfsL(pos+1,[(syn[t]+c[1][t])%P for t in range(r)],vals+[-1],wt+1)
 dfsL(0,[0]*r,[],0); t2=time.time()
 w=[u**wt for wt in weights]; Z=sum(w); Ea=sum(wi*wt for wi,wt in zip(w,weights))/Z; target=Ea*LN; Cf=sum((x/Z)**2 for x in w)
 EC=[];Eneg=[];Eph=[]; hist={}
 for wt in weights: hist[wt]=hist.get(wt,0)+1
 for i in range(n):
  groups={}
  for dd,wi in zip(D,w):
   pref=tuple(dd[:i]); mp=groups.setdefault(pref,{}); mp[dd[i]]=mp.get(dd[i],0.0)+wi/Z
  ec=en=ep=0.0
  for pref,mp in groups.items():
   mass=sum(mp.values()); C=sum((v/mass)**2 for v in mp.values()); ec+=mass*C; en+=mass*(-math.log(C)); ep+=mass*phi(C)
  EC.append(ec); Eneg.append(en); Eph.append(ep)
 return {"n":n,"rank":r,"D_size":len(D),"Z":Z,"Ea":Ea,"target":target,"C_full":Cf,"R2":sum(Eneg)-target,"R_J":sum(-math.log(c) for c in EC)-target,"R_phi":sum(Eph)-target,"R_full":-math.log(Cf)-target,"EC":EC,"wt_hist":dict(sorted(hist.items())),"t_right":t1-t0,"t_total":t2-t0,"sample_D":D[:3]}
out={"candidates":{}}
for name,K in (("n21_ll",K21),("n24_ll",K24)):
 print("start",name,flush=True); rk=rank_mod(K); br=brute(K); ev=eval_mitm(K); out["candidates"][name]={"K":K,"rank":rk,"brute":br,"eval":ev}; print(name,"rank",rk,"brute",br,"eval",{k:ev[k] for k in ("D_size","Z","Ea","target","C_full","R2","R_J","R_phi","R_full","t_total")},flush=True)
with open("outputs/audit_phase72_lowerleft_v2_clean.json","w") as f: json.dump(out,f,indent=2)
