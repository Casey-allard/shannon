#!/usr/bin/env python3
import json,math,time
import numpy as np
P=7;u=1/(2*math.cos(math.pi/7));LN=math.log(1/u)
K=[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
def rank_mod(K):
 M=[r[:] for r in K];rank=0
 for c in range(len(M[0])):
  q=next((r for r in range(rank,len(M)) if M[r][c]%P),None)
  if q is None: continue
  M[rank],M[q]=M[q],M[rank];inv=pow(M[rank][c],-1,P);M[rank]=[(x*inv)%P for x in M[rank]]
  for r in range(len(M)):
   if r!=rank and M[r][c]%P:
    f=M[r][c];M[r]=[(M[r][j]-f*M[rank][j])%P for j in range(len(M[0]))]
  rank+=1
 return rank
def brute(K,batch=200000):
 k=len(K);total=P**k;A=np.array(K,dtype=np.int16);bad=good=0
 for s in range(0,total,batch):
  idx=np.arange(s,min(s+batch,total),dtype=np.int64);co=np.zeros((len(idx),k),dtype=np.int16);z=idx.copy()
  for j in range(k): co[:,j]=z%P;z//=P
  W=(co@A)%P;h=((W==3)|(W==4)).any(axis=1)
  if s==0:h[0]=True
  bad+=int((~h).sum());good+=int(h.sum())-(1 if s==0 else 0)
 return {"tuples":total,"nonzero":total-1,"good":good,"bad":bad}
def phi(C):
 if C>=1-1e-15:return 0.0
 best=1e9
 for mm in range(1,8):
  for k in range(1,mm):
   if C<1/mm-1e-12:continue
   d2=(C-1/mm)*mm/(k*(mm-k))
   if d2<-1e-14:continue
   dl=math.sqrt(max(d2,0));a=1/mm-k*dl/mm;b=a+dl
   if a<-1e-12:continue
   a=max(a,0);H=-k*(b*math.log(b) if b>0 else 0)-(mm-k)*(a*math.log(a) if a>0 else 0)
   best=min(best,H)
 return best
def eval_mitm(K):
 r=len(K);n=len(K[0]);mid=n//2
 contrib=[[[K[t][j]%P for t in range(r)],[(-K[t][j])%P for t in range(r)]] for j in range(n)];p7=[P**t for t in range(r)];right={};t0=time.time()
 def enc(s):
  x=0
  for t in range(r): x+=s[t]*p7[t]
  return x
 def dfsR(pos,syn,code,wt):
  if pos==n: right.setdefault(enc(syn),[]).append((code,wt));return
  c=contrib[pos];dfsR(pos+1,syn,code*3,wt);dfsR(pos+1,[(syn[t]+c[0][t])%P for t in range(r)],code*3+1,wt+1);dfsR(pos+1,[(syn[t]+c[1][t])%P for t in range(r)],code*3+2,wt+1)
 dfsR(mid,[0]*r,0,0);t1=time.time();D=[];weights=[]
 def dfsL(pos,syn,vals,wt):
  if pos==mid:
   arr=right.get(enc([(-x)%P for x in syn]))
   if arr:
    for rc,rw in arr:
     c=rc;tail=[]
     for _ in range(n-mid): tail.append(c%3-1);c//=3
     tail.reverse();D.append(vals+tail);weights.append(wt+rw)
   return
  c=contrib[pos];dfsL(pos+1,syn,vals+[0],wt);dfsL(pos+1,[(syn[t]+c[0][t])%P for t in range(r)],vals+[1],wt+1);dfsL(pos+1,[(syn[t]+c[1][t])%P for t in range(r)],vals+[-1],wt+1)
 dfsL(0,[0]*r,[],0);t2=time.time();w=[u**wt for wt in weights];Z=sum(w);Ea=sum(wi*wt for wi,wt in zip(w,weights))/Z;target=Ea*LN;Cf=sum((x/Z)**2 for x in w);EC=[];En=[];Ep=[];hist={}
 for wt in weights: hist[wt]=hist.get(wt,0)+1
 for i in range(n):
  groups={}
  for dd,wi in zip(D,w):
   pref=tuple(dd[:i]);mp=groups.setdefault(pref,{});mp[dd[i]]=mp.get(dd[i],0.0)+wi/Z
  ec=en=ep=0.0
  for mp in groups.values():
   mass=sum(mp.values());C=sum((v/mass)**2 for v in mp.values());ec+=mass*C;en+=mass*(-math.log(C));ep+=mass*phi(C)
  EC.append(ec);En.append(en);Ep.append(ep)
 return {"D_size":len(D),"Z":Z,"Ea":Ea,"target":target,"C_full":Cf,"R2":sum(En)-target,"R_J":sum(-math.log(c) for c in EC)-target,"R_phi":sum(Ep)-target,"R_full":-math.log(Cf)-target,"EC":EC,"wt_hist":dict(sorted(hist.items())),"t_total":t2-t0}
rk=rank_mod(K);br=brute(K);ev=eval_mitm(K);out={"K":K,"rank":rk,"brute":br,"eval":ev}
with open("outputs/audit_phase73_D7317_clean.json","w") as fh: json.dump(out,fh,indent=2)
print("rank",rk,"brute",br);print({k:ev[k] for k in ("D_size","Z","Ea","target","C_full","R2","R_J","R_phi","R_full","t_total")});print("hist",ev["wt_hist"]);print("EC",ev["EC"])
