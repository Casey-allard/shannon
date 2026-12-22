#!/usr/bin/env python3
"""Independent n12 witness K rank/hitting/D-trie metrics for original/best swap/hill permutations."""
import itertools,math,json
from collections import defaultdict
K0=[[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]]; P=7;n=12
u=1/(2*math.cos(math.pi/7)); ln=math.log
def permK(perm): return [[row[i] for i in perm] for row in K0]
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
def evalK(K):
 rk=rank_mod(K); Kset=[tuple(sum(at[t]*K[t][i] for t in range(len(K)))%P for i in range(n)) for at in itertools.product(range(P),repeat=len(K))]
 bad=sum(1 for k in set(Kset) if k!=(0,)*n and not any(x in(3,4) for x in k))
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
 R2=sum(Eneg)-target; Rphi=sum(Ephi)-target; RJ=sum(-ln(c) for c in EC)-target; Rfull=-ln(Cfull)-target
 return {"K":K,"rank":rk,"num_codewords":len(set(Kset)),"hitting_bad":bad,"D_size":len(D),"Z":Z,"Ea":Ea,"target":target,"C_full":Cfull,"R2":R2,"R_J":RJ,"R_phi":Rphi,"R_full":Rfull}
import itertools,json,math
K9=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
M=[[2,0,1,1,4,4,4,1,1],[0,0,4,4,2,5,6,4,4],[6,6,4,2,2,3,1,2,4]]
K18=[K9[i]+M[i] for i in range(3)]+[[0]*9+K9[i] for i in range(3)]
rank=rank_mod(K18)
# hitting over all F7^3 x F7^3 codewords
hitbad=0
for uu in itertools.product(range(7),repeat=3):
 for v in itertools.product(range(7),repeat=3):
  if all(x==0 for x in uu) and all(x==0 for x in v): continue
  w=[(sum(uu[t]*K18[t][j] for t in range(3))+sum(v[t]*K18[t+3][j] for t in range(3)))%7 for j in range(18)]
  if not any(x in (3,4) for x in w): hitbad+=1
D9=[d for d in itertools.product((-1,0,1),repeat=9) if all(sum(K9[r][i]*d[i] for i in range(9))%7==0 for r in range(3))]
from collections import defaultdict
by=defaultdict(list)
for d in itertools.product((-1,0,1),repeat=9):
 s=tuple(sum(K9[r][i]*d[i] for i in range(9))%7 for r in range(3)); by[s].append(d)
ds=[]; wt=[]
for dB in D9:
 s=tuple(sum(M[r][i]*dB[i] for i in range(9))%7 for r in range(3)); need=tuple((-x)%7 for x in s)
 for dA in by.get(need,[]):
  ds.append(dA+dB); wt.append(sum(1 for x in dA if x)+sum(1 for x in dB if x))
ww=[u**k for k in wt]; Z=sum(ww); q=[x/Z for x in ww]; E=sum(qi*k for qi,k in zip(q,wt)); target=E*math.log(1/u); Cfull=sum(x*x for x in q); Rfull=-math.log(Cfull)-target
leaves=[(ds[i],ww[i],wt[i]) for i in range(len(ds))]
EC=[0.0]*18; Elog=[0.0]*18; Ephi=[0.0]*18
def rec(i,idxs,prob):
 if i==18: return
 groups={}
 for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
 ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
 if tot<=0: return
 Cc=sum((x/tot)**2 for x in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-math.log(Cc)); Ephi[i]+=prob*phi(Cc)
 if i<17:
  for a,ids in groups.items():
   x=ws[a]
   if x>0: rec(i+1,ids,prob*x/tot)
rec(0,list(range(len(leaves))),1.0)
out={"K18_rows":K18,"rank":rank,"hitting_bad_117648":hitbad,"D9_size":len(D9),"cube9_size":sum(len(v) for v in by.values()),"D18_size":len(ds),"Ea":E,"target":target,"C_full":Cfull,"R2":sum(Elog)-target,"R_phi":sum(Ephi)-target,"R_J":sum(-math.log(c) for c in EC)-target,"R_full":Rfull,"original_bug_D41_note":"original w2 eval used only dA in D9; true K18 allows all dA in cube9 satisfying K9 dA = -M dB; corrected D2233-2463","reported_fixed_w2":{"R2":0.7609686369039794,"R_phi":1.2961604004454266}}
print(json.dumps(out,indent=2))
