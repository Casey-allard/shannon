"""Independent direct verification of SA order candidate Rphi .5642481330892415."""
import itertools,json,math,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; ln=math.log
u=1.0/(2*math.cos(math.pi/7))
def phi(C):
 if C<=1/7+1e-14: return ln(7)
 if C>=1-1e-14: return 0.0
 best=1e18
 for m in range(2,8):
  if m*C<1-1e-12: continue
  for k in range(1,m):
   d2=(m*C-1)/(k*(m-k))
   if d2<-1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-k*d)/m;b=a+d
   if a<-1e-12 or b>1+1e-12: continue
   a=max(a,0);b=min(b,1);H=0
   if b>0:H-=k*b*ln(b)
   if a>0:H-=(m-k)*a*ln(a)
   best=min(best,H)
 return best
def rref(rows):
 R=[[int(x)%7 for x in r] for r in rows];m=len(R);r=0
 for c in range(12):
  p=next((i for i in range(r,m) if R[i][c]%7),None)
  if p is None: continue
  R[r],R[p]=R[p],R[r];iv=pow(R[r][c],-1,7);R[r]=[(x*iv)%7 for x in R[r]]
  for i in range(m):
   if i!=r and R[i][c]%7:
    f=R[i][c]%7;R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(12)]
  r+=1
 return R[:r]
K0=[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]
order=[0,1,2,4,5,8,6,9,7,10,11,3]
K=[[row[order[j]] for j in range(12)] for row in K0]
R=rref(K); print("R",R,"rank",len(R),flush=True)
combos=np.array([(a,b,c,d) for a in range(7) for b in range(7) for c in range(7) for d in range(7) if (a,b,c,d)!=(0,0,0,0)],dtype=np.int16)
vals=(combos@np.array(R,dtype=np.int16))%7; bad=int((~np.any((vals==3)|(vals==4),axis=1)).sum()); print("hitting bad",bad,flush=True)
D=[]; wtl=[]
for h in itertools.product((-1,0,1),repeat=12):
 if all(sum(R[t][i]*h[i] for i in range(12))%7==0 for t in range(4)):
  D.append(h);wtl.append(sum(1 for x in h if x!=0))
print("D",len(D),"wts",{w:wtl.count(w) for w in sorted(set(wtl))},flush=True)
leaves=[(D[i],u**wtl[i],wtl[i]) for i in range(len(D))]; z=sum(x[1] for x in leaves); q=[x[1]/z for x in leaves]
Ea=sum(qi*wt for qi,(d,w,wt) in zip(q,leaves)); target=Ea*ln(1/u); Cfull=sum(qi*qi for qi in q)
EC=[0.0]*12;Elog=[0.0]*12;Ephi=[0.0]*12
def rec(i,idxs,prob):
 if i==12:return
 groups={}
 for j in idxs: groups.setdefault(leaves[j][0][i],[]).append(j)
 ws={a:sum(leaves[j][1] for j in ids) for a,ids in groups.items()};tot=sum(ws.values())
 if tot<=0:return
 Cc=sum((x/tot)**2 for x in ws.values());EC[i]+=prob*Cc;Elog[i]+=prob*(-ln(Cc));Ephi[i]+=prob*phi(Cc)
 if i<11:
  for a,ids in groups.items():
   x=ws[a]
   if x>0:rec(i+1,ids,prob*x/tot)
rec(0,list(range(len(leaves))),1.0)
R2=sum(Elog)-target; Rp=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target; Rf=-ln(Cfull)-target
out={"K_rref":[list(r) for r in R],"order_from_D153":order,"rank":len(R),"hitting_bad":bad,"D":len(D),"E_a":Ea,"target":target,"C_full":Cfull,"R2":R2,"R_phi":Rp,"R_J":RJ,"R_full":Rf,"EC":EC}
(OUT/"02_verify_new.json").write_text(json.dumps(out,indent=2))
print(json.dumps({k:out[k] for k in ("D","R2","R_phi","R_J","R_full","hitting_bad")},indent=2),flush=True)
