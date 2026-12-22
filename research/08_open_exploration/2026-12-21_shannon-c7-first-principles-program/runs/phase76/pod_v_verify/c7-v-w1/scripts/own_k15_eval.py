#!/usr/bin/env python3
"""Own from-scratch general rank5 n15 evaluator: RREF, brute hitting16806, MITM box D, exact trie."""
import itertools,math,time,json,sys
u=1/(2*math.cos(math.pi/7)); ln1u=math.log(1/u)
def phi(C):
 if C>=1-1e-15:return 0.0
 best=1e99
 for m in range(2,8):
  if C<1/m-1e-14:continue
  for k in range(1,m):
   d2=((C-1/m)*m)/(k*(m-k))
   if d2<-1e-12:continue
   dd=math.sqrt(max(0.0,d2)); aa=(1-k*dd)/m; bb=aa+dd
   if aa<-1e-10 or bb>1+1e-10:continue
   H=0.0
   if bb>0:H-=k*bb*math.log(bb)
   if aa>0:H-=(m-k)*aa*math.log(aa)
   best=min(best,H)
 return best
def rref(rows):
 A=[[int(x)%7 for x in r] for r in rows];m=len(A);n=len(A[0]);r=0;piv=[]
 for c in range(n):
  pr=next((i for i in range(r,m) if A[i][c]%7),None)
  if pr is None:continue
  A[r],A[pr]=A[pr],A[r];iv=pow(A[r][c]%7,-1,7);A[r]=[(x*iv)%7 for x in A[r]]
  for i in range(m):
   if i!=r and A[i][c]%7:
    f=A[i][c]%7;A[i]=[(A[i][j]-f*A[r][j])%7 for j in range(n)]
  piv.append(c);r+=1
  if r==m:break
 return A[:r],piv
def hitting(K):
 R,piv=rref(K);A=[r for r in R];r=len(A);n=len(A[0]);bad=0;total=0
 for cs in itertools.product(range(7),repeat=r):
  if not any(cs):continue
  total+=1;v=[sum(cs[t]*A[t][j] for t in range(r))%7 for j in range(n)]
  if not any(x==3 or x==4 for x in v):bad+=1
 return bad,total
def D_mitm(K):
 R,piv=rref(K);nk=7
 # left offsets length7, right length8
 left={}
 for d in itertools.product((0,1,-1),repeat=nk):
  wt=sum(1 for x in d if x!=0);sy=tuple(sum(R[t][j]*d[j] for j in range(nk))%7 for t in range(len(R)))
  left.setdefault(sy,[]).append((d,wt,u**wt))
 right={}
 for d in itertools.product((0,1,-1),repeat=8):
  wt=sum(1 for x in d if x!=0);sy=tuple(sum(R[t][nk+j]*d[j] for j in range(8))%7 for t in range(len(R)))
  right.setdefault(sy,[]).append((d,wt,u**wt))
 out=[]
 for sy,L in left.items():
  target=tuple((-x)%7 for x in sy);Rg=right.get(target)
  if not Rg:continue
  for d1,w1,t1 in L:
   for d2,w2,t2 in Rg:out.append((d1+d2,w1+w2,t1*t2))
 return out
def stats(D,n):
 Z=sum(x[2] for x in D);Ea=sum(x[1]*x[2] for x in D)/Z;target=Ea*ln1u;Cfull=sum((x[2]/Z)**2 for x in D)
 EC=[0.0]*n;EL=[0.0]*n;EP=[0.0]*n
 def rec(its,depth,den):
  groups={}
  for it in its:
   z=it[0][depth];groups[z]=groups.get(z,0.0)+it[2]
  mass=den/Z;qz=[v/den for v in groups.values()];C=sum(v*v for v in qz);ph=phi(C)
  EC[depth]+=mass*C;EL[depth]+=mass*(-math.log(C));EP[depth]+=mass*ph
  if depth==n-1:return
  for z,v in groups.items():rec([it for it in its if it[0][depth]==z],depth+1,v)
 rec(D,0,Z)
 return {'D':len(D),'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'R_phi':sum(EP)-target,'R2':sum(EL)-target,'RJ':sum(-math.log(x) for x in EC)-target,'Rfull':-math.log(Cfull)-target,'EC':EC}
def evalk(K):
 R,piv=rref(K);t=time.time();bad,total=hitting(R);D=D_mitm(R);st=stats(D,len(R[0]));st.update({'RREF':R,'pivots':piv,'rank':len(R),'hitting_bad':bad,'hitting_nonzero':total,'wall':round(time.time()-t,3)});return st
if __name__=='__main__':
 K=[[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
 r=evalk(K);print({k:r[k] for k in ['rank','pivots','hitting_bad','hitting_nonzero','D','Z','Ea','target','Cfull','R_phi','R2','RJ','Rfull','wall']});print('EC',r['EC'])
