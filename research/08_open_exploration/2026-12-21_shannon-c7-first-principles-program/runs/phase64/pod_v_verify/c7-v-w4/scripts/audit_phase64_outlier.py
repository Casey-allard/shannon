#!/usr/bin/env python3
import itertools,math,json
from collections import defaultdict
K=[[1, 0, 0, 0, 2, 0, 0, 2, 0, 4, 5, 4], [0, 1, 0, 0, 2, 0, 0, 0, 0, 3, 5, 0], [0, 0, 1, 0, 2, 4, 0, 0, 0, 0, 0, 0], [0, 0, 0, 1, 3, 0, 5, 3, 4, 6, 4, 4]]
P=7;n=12;u=1/(2*math.cos(math.pi/7)); ln=math.log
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
 if C>=1-1e-15: return 0.0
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
rk=rank_mod(K); Kset=[tuple(sum(at[t]*K[t][i] for t in range(len(K)))%P for i in range(n)) for at in itertools.product(range(P),repeat=len(K))]
bad=sum(1 for k in set(Kset) if k!=(0,)*n and not any(x in (3,4) for x in k))
D=[]
for d in itertools.product((-1,0,1),repeat=n):
 if all(sum(K[r][i]*d[i] for i in range(n))%P==0 for r in range(len(K))): D.append(d)
weights=[u**sum(1 for x in d if x) for d in D]; Z=sum(weights)
Ea=sum(w*sum(1 for x in d if x) for d,w in zip(D,weights))/Z; target=Ea*ln(1/u); Cfull=sum((w/Z)**2 for w in weights)
EC=[];Eneg=[];Ephi=[]
for i in range(n):
 groups=defaultdict(lambda: defaultdict(float))
 for d,w in zip(D,weights): groups[d[:i]][d[i]]+=w/Z
 ec=0;en=0;ep=0
 for pref,mp in groups.items():
  mass=sum(mp.values()); C=sum((v/mass)**2 for v in mp.values())
  ec+=mass*C; en+=mass*(-ln(C)); ep+=mass*phi(C)
 EC.append(ec);Eneg.append(en);Ephi.append(ep)
out={"Iq":(12-rk)*math.log(7)-math.log(Z)-target,"ratio_Iq_Rphi":((12-rk)*math.log(7)-math.log(Z)-target)/(sum(Ephi)-target),"K":K,"source":"phase62 archive max ratio candidate","rank":rk,"num_codewords":len(set(Kset)),"hitting_bad":bad,"D_size":len(D),"Z":Z,"Ea":Ea,"target":target,"C_full":Cfull,"R2":sum(Eneg)-target,"R_J":sum(-ln(c) for c in EC)-target,"R_phi":sum(Ephi)-target,"R_full":-ln(Cfull)-target,"EC":EC,"Ephi":Ephi,"Eneg":Eneg}
print(json.dumps(out,indent=2))
