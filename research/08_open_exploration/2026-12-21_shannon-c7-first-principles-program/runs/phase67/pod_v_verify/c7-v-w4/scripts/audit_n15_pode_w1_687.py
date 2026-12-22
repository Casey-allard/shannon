#!/usr/bin/env python3
import itertools,math,json
from collections import defaultdict
P=7;n=15;u=1/(2*math.cos(math.pi/7)); ln=math.log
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
   if d2<-1e-14: continue
   dl=math.sqrt(max(d2,0.0)); a=1.0/mm-k*dl/mm; b=a+dl
   if a<-1e-12: continue
   a=max(a,0.0); H=-k*(b*math.log(b) if b>0 else 0)-(mm-k)*(a*math.log(a) if a>0 else 0)
   if H<best:best=H
 return best
def evalK(K):
 rk=rank_mod(K)
 words=set(tuple(sum(a[t]*K[t][i] for t in range(5))%P for i in range(n)) for a in itertools.product(range(P),repeat=5))
 bad=sum(1 for k in words if k!=(0,)*n and not any(x in (3,4) for x in k))
 # D via meet-in-middle split 7+8
 right=defaultdict(list)
 for dr in itertools.product((-1,0,1),repeat=8):
  syn=tuple(sum(K[r][7+i]*dr[i] for i in range(8))%P for r in range(5))
  right[syn].append((dr,sum(1 for x in dr if x)))
 D=[]
 for dl in itertools.product((-1,0,1),repeat=7):
  synL=tuple(sum(K[r][i]*dl[i] for i in range(7))%P for r in range(5))
  tgt=tuple((-x)%P for x in synL)
  wl=sum(1 for x in dl if x)
  for dr,wr in right.get(tgt,[]): D.append(dl+dr)
 weights=[u**sum(1 for x in d if x) for d in D]; Z=sum(weights)
 Ea=sum(w*sum(1 for x in d if x) for d,w in zip(D,weights))/Z; target=Ea*ln(1/u); Cfull=sum((w/Z)**2 for w in weights)
 EC=[];Ephi=[];Eneg=[]
 for i in range(n):
  groups=defaultdict(lambda: defaultdict(float))
  for d,w in zip(D,weights): groups[d[:i]][d[i]]+=w/Z
  ec=0;en=0;ep=0
  for pref,mp in groups.items():
   mass=sum(mp.values()); C=sum((v/mass)**2 for v in mp.values())
   ec+=mass*C; en+=mass*(-ln(C)); ep+=mass*phi(C)
  EC.append(ec);Eneg.append(en);Ephi.append(ep)
 return {"K":K,"rank":rk,"num_words":len(words),"hitting_nonzero":len(words)-1,"hitting_bad":bad,"D_size":len(D),"Z":Z,"Ea":Ea,"target":target,"C_full":Cfull,"R2":sum(Eneg)-target,"R_J":sum(-ln(c) for c in EC)-target,"R_phi":sum(Ephi)-target,"R_full":-ln(Cfull)-target,"EC":EC,"Ephi":Ephi,"Eneg":Eneg}
K3=[[1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0], [0, 1, 0, 2, 0, 0, 0, 3, 0, 6, 0, 0, 1, 0, 0], [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 4, 0, 1], [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0]]
K3b=[[1, 0, 0, 3, 4, 0, 0, 0, 0, 0, 1, 2, 0, 0, 1], [0, 1, 0, 2, 0, 6, 0, 0, 0, 0, 3, 0, 0, 0, 1], [0, 0, 1, 0, 0, 0, 0, 0, 2, 5, 0, 0, 0, 3, 0], [0, 0, 0, 0, 0, 5, 0, 1, 0, 0, 0, 0, 0, 0, 4], [0, 0, 0, 0, 0, 0, 1, 0, 0, 3, 0, 5, 5, 0, 0]]
out={'reported_Rphi':0.6874849560509868,'eval_K_order':evalK(K3),'eval_K_inv':evalK(K3b)}
print(json.dumps(out,indent=2))
