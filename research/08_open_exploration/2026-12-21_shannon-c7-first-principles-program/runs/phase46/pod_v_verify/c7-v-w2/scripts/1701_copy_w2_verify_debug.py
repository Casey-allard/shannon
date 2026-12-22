"""Independent verification of n12 D171 swap[6,11] R2 negative candidate."""
import itertools,json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=Path("/tmp")
u=1.0/(2*math.cos(math.pi/7)); ln=math.log
K0=[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]
order=[0,1,2,3,4,5,11,7,8,9,10,6]
K=[[row[order[j]] for j in range(12)] for row in K0]
def rref(rows):
 R=[[int(x)%7 for x in r] for r in rows]; r=0
 for c in range(12):
  pr=next((i for i in range(r,len(R)) if R[i][c]%7),None)
  if pr is None: continue
  R[r],R[pr]=R[pr],R[r]; iv=pow(R[r][c],-1,7); R[r]=[(x*iv)%7 for x in R[r]]
  for i in range(len(R)):
   if i!=r and R[i][c]%7:
    f=R[i][c]%7; R[i]=[(R[i][j]-f*R[r][j])%7 for j in range(12)]
  r+=1
 return R[:r]
R=rref(K); print("K",R,"rank",len(R),flush=True)
# hitting direct enumerate nonzero combos
bad=0; hits=0
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if a==b==c==d==0: continue
    if any((a*R[0][i]+b*R[1][i]+c*R[2][i]+d*R[3][i])%7 in (3,4) for i in range(12)): hits+=1
    else: bad+=1
print("hitting",hits,"bad",bad,flush=True)
# direct D filter
cube=[]; cw=[]
for h in itertools.product((-1,0,1),repeat=12):
 if all(sum(R[t][i]*h[i] for i in range(12))%7==0 for t in range(4)):
  cube.append(h); cw.append(sum(1 for x in h if x!=0))
print("D size",len(cube),"weight hist",{w:cw.count(w) for w in sorted(set(cw))},flush=True)
leaves=[(h,u**wt,wt) for h,wt in zip(cube,cw)]; z=sum(w for h,w,wt in leaves); q=[w/z for h,w,wt in leaves]
E=sum(qi*wt for qi,(h,w,wt) in zip(q,leaves)); target=E*ln(1/u); Cfull=sum(qi*qi for qi in q); Rfull=-ln(Cfull)-target
EC=[0.0]*12; Elog=[0.0]*12; Ephi=[0.0]*12; print("DEBUG qsum",sum(q),"Cfull",Cfull,"len",len(q))
# phi inline import from first script? use simple
pc={}
def phi(C):
 if C<=1/7+1e-14: return ln(7)
 if C>=1-1e-14: return 0.0
 key=round(C,12)
 if key in pc: return pc[key]
 best=float('inf')
 for m in range(2,8):
  if m*C<1-1e-12: continue
  for k in range(1,m):
   d2=(m*C-1)/(k*(m-k))
   if d2<-1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
   if a<-1e-12 or b>1+1e-12: continue
   a=max(a,0); b=min(b,1); H=0
   if b>0: H-=k*b*ln(b)
   if a>0: H-=(m-k)*a*ln(a)
   if H<best: best=H
 pc[key]=best; return best
def rec(i,idxs,prob):
 if i==12: return
 groups={}
 for j in idxs: groups.setdefault(cube[j][i],[]).append(j)
 ws={a:sum(q[j] for j in ids) for a,ids in groups.items()}; tot=sum(ws.values())
 if tot<=0: return
 Cc=sum((w/tot)**2 for w in ws.values()); EC[i]+=prob*Cc; Elog[i]+=prob*(-ln(Cc)); Ephi[i]+=prob*phi(Cc)
 if i==0: print("DEBUG root tot",tot,"Cc",Cc,"prob",prob,"ws",ws)
 if i==1: print("DEBUG i1 prob",prob,"tot",tot,"Cc",Cc)
 if i<11:
  for a,ids in groups.items():
   w=ws[a]
   if w>0: rec(i+1,ids,prob*w/tot)
rec(0,list(range(len(leaves))),1.0)
R2=sum(Elog)-target; Rphi=sum(Ephi)-target; RJ=-sum(ln(x) for x in EC)-target
out={"K":R,"order":order,"D":len(cube),"E_a":E,"target":target,"C_full":Cfull,"R2":R2,"R_phi":Rphi,"R_J":RJ,"R_full":Rfull,"EC":EC,"hitting_bad":bad}
(OUT/"02_verify_neg.json").write_text(json.dumps(out,indent=2))
print(json.dumps({k:out[k] for k in ("D","E_a","target","C_full","R2","R_phi","R_J","R_full")},indent=2),flush=True)
