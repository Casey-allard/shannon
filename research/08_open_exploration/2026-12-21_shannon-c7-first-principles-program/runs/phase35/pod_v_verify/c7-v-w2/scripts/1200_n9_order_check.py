import itertools,math
import numpy as np
u=1/(2*math.cos(math.pi/7)); ln=math.log; ln1u=math.log(1/u)
phi_cache={}
def phi(C):
 if C>=1-1e-14: return 0.0
 if C<=1/7+1e-14: return math.log(7)
 key=round(float(C),12)
 if key in phi_cache: return phi_cache[key]
 best=float('inf')
 for m in range(2,8):
  if m*C<1-1e-12: continue
  for k in range(1,m):
   d2=(m*C-1)/(k*(m-k))
   if d2<-1e-12: continue
   d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
   if a<-1e-12 or b>1+1e-12: continue
   a=max(a,0); b=min(b,1); H=0.0
   if b>0: H-=k*b*math.log(b)
   if a>0: H-=(m-k)*a*math.log(a)
   if H<best: best=H
 phi_cache[key]=best; return best
K0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
# rref mod7
def rref(A):
 A=np.array(A,dtype=np.int64)%7; rows,cols=A.shape; r=0; piv=[]
 for c in range(cols):
  p=next((i for i in range(r,rows) if A[i,c]%7),None)
  if p is None: continue
  A[[r,p]]=A[[p,r]]; inv=pow(int(A[r,c]),-1,7); A[r]=(A[r]*inv)%7
  for i in range(rows):
   if i!=r and A[i,c]%7:
    A[i]=(A[i]-int(A[i,c])*A[r])%7
  piv.append(c); r+=1
  if r==rows: break
 return A[:r],piv
def check(K,name):
 K=np.array(K,dtype=np.int64)%7
 # nonzero hitting all342
 hit=all(any(x in (3,4) for x in ((a*K[0]+b*K[1]+c*K[2])%7)) for a,b,c in itertools.product(range(7),repeat=3) if any((a,b,c)))
 D=[]
 for d in itertools.product((0,1,6),repeat=9):
  if not np.all((K@np.array(d,dtype=np.int64))%7==0): continue
  wt=sum(1 for x in d if x); D.append((tuple(-1 if x==6 else x for x in d),u**wt,wt))
 Z=sum(w for d,w,wt in D); Ea=sum(w*wt for d,w,wt in D)/Z; target=Ea*ln1u
 EC=[0.0]*9; EL=[0.0]*9; EP=[0.0]*9
 def rec(i,items,prob):
  if i==9:return
  groups={}
  for d,w,wt in items: groups.setdefault(d[i],[]).append((d,w,wt))
  C=0.0
  for a,arr in groups.items():
   w=sum(x[1] for x in arr); pr=w/prob; C+=pr*pr
  EC[i]+=prob*C if False else 0
  for a,arr in groups.items():
   w=sum(x[1] for x in arr); pr=w/prob
  EC[i]+=(prob/Z)*C; EL[i]+=(prob/Z)*(-math.log(C)); EP[i]+=(prob/Z)*phi(C)
  for a,arr in groups.items():
   w=sum(x[1] for x in arr)
   if i+1<9: rec(i+1,arr,w)
 rec(0,D,Z)
 RJ=-sum(math.log(x) for x in EC)-target; R2=sum(EL)-target; Rphi=sum(EP)-target; Cfull=sum((w/Z)**2 for d,w,wt in D); Rfull=-math.log(Cfull)-target
 rr,piv=rref(K); print(name,"hit",hit,"RREFpiv",piv,"D",len(D),"Ea",Ea,"R2",R2,"Rphi",Rphi,"RJ",RJ,"Rfull",Rfull); return R2,Rphi
print("RREF n9best rows",rref(K0)[0].tolist())
check(K0,"identity")
# coordinate permutation swap columns 0,1
p=list(range(9)); p[0],p[1]=p[1],p[0]; Kp=K0[:,p]
check(Kp,"swap01")
# reverse order maybe
Krev=K0[:,::-1]; check(Krev,"reverse")
# swap columns 6,8
p=list(range(9)); p[6],p[8]=p[8],p[6]; check(K0[:,p],"swap68")
