#!/usr/bin/env python3
"""Independent exact verification of Phase-87 new n9 candidates: RREF/brute342/full signed-kernel D/high-precision Decimal stats (phi envelope)."""
import sys,json,itertools,time
from decimal import Decimal,getcontext
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from own_n18new_eval import rref
from own_eval_generic_phase75 import evalk
getcontext().prec=230
D0=Decimal(0);D1=Decimal(1);D2=Decimal(2)
def dpi():
 def atan_inv(n):
  x=D1/Decimal(n);x2=x*x;term=x;s=x;k=0
  while True:
   k+=1;term=-term*x2;add=term/Decimal(2*k+1)
   if abs(add)<Decimal(10)**(-225):break
   s+=add
  return s
 return Decimal(16)*atan_inv(5)-Decimal(4)*atan_inv(239)
PI=dpi()
def dcos(x):
 term=D1;s=D1;k=0
 while True:
  k+=1;term=-term*x*x/Decimal((2*k-1)*(2*k))
  if abs(term)<Decimal(10)**(-225):break
  s+=term
 return s
COS=Dcos0=dcos(PI/Decimal(7));U=D1/(D2*COS);LN1U=-(U.ln())
def dphi(C):
 if C>=D1:return D0
 best=None
 for m in range(2,8):
  mm=Decimal(m)
  if C < D1/mm:continue
  for k in range(1,m):
   kk=Decimal(k);mk=Decimal(m-k)
   d2=((C-D1/mm)*mm)/(kk*mk)
   if d2<0:continue
   dd=d2.sqrt();aa=(D1-kk*dd)/mm;bb=aa+dd
   if aa<0 or bb>D1:continue
   H=D0
   if bb>0:H-=kk*bb*bb.ln()
   if aa>0:H-=mk*aa*aa.ln()
   if best is None or H<best:best=H
 return best if best is not None else D0
def exact_stats_from_K(K):
 R,piv=rref(K);rk=len(R);n=len(R[0]);t0=time.time();D=[]
 for d in itertools.product((0,1,-1),repeat=n):
  sy=tuple(sum(R[r][j]*d[j] for j in range(n))%7 for r in range(rk))
  if all(x==0 for x in sy):
   w=sum(1 for x in d if x!=0);D.append((d,w,U**w))
 Z=sum(t for d,w,t in D);Ea=sum(Decimal(w)*t for d,w,t in D)/Z;target=Ea*LN1U;Cfull=sum((t/Z)**2 for d,w,t in D)
 EC=[D0]*n;EL=[D0]*n;EP=[D0]*n;cache={}
 def phi_cached(C):
  if C not in cache:cache[C]=dphi(C)
  return cache[C]
 def rec(items,depth,den):
  groups={}
  for d,w,t in items:
   z=d[depth];groups[z]=groups.get(z,D0)+t
  mass=den/Z;qs=[v/den for v in groups.values()];C=sum(v*v for v in qs)
  EC[depth]+=mass*C;EL[depth]+=-mass*C.ln();EP[depth]+=mass*phi_cached(C)
  if depth==n-1:return
  for z in groups:rec([it for it in items if it[0][depth]==z],depth+1,groups[z])
 rec(D,0,Z)
 Rphi=sum(EP)-target;R2=sum(EL)-target;RJ=-sum(x.ln() for x in EC)-target;Rfull=-Cfull.ln()-target
 return {'K':K,'RREF':R,'rank':rk,'pivots':piv,'D':len(D),'weight_hist':dict(sorted(Counter(w for d,w,t in D).items())),'Z':str(Z),'Ea':str(Ea),'target':str(target),'Cfull':str(Cfull),'HminusL':str(Z.ln()),'EC':[str(x) for x in EC],'R_phi':str(Rphi),'R2':str(R2),'RJ':str(RJ),'Rfull':str(Rfull),'D_vectors':[d for d,w,t in D],'wall':round(time.time()-t0,3)}
if __name__=='__main__':
 root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
 cands={
  'w1_csA':[[1,0,0,2,5,3,4,4,0],[0,1,0,0,0,3,5,0,0],[0,0,1,0,3,6,3,0,2]],
  'w2_sa_single':[[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]],
  'w2_sa_wide':[[1,0,0,2,3,0,3,4,5],[0,1,0,0,5,0,0,3,0],[0,0,1,0,3,5,0,2,4]],
  'w2_struct':[[1,0,0,5,1,6,0,2,3],[0,1,0,0,5,3,0,0,0],[0,0,1,0,6,3,2,3,0]],
 }
 out={}
 for name,K in cands.items():
  f=evalk(K);print(name,'float',{k:f[k] for k in ['rank','pivots','D','hitting','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull']},'hist',f['weight_hist'],flush=True)
  ex=exact_stats_from_K(K);print(name,'EXACT Rphi',ex['R_phi'][:190],'R2',ex['R2'][:90],'RJ',ex['RJ'][:90],'Rfull',ex['Rfull'][:90],'wall',ex['wall'],flush=True)
  out[name]={'float':f,'exact':ex}
 json.dump(out,open('outputs/own_new_n9_candidates_exact_phase87.json','w'),indent=1)
