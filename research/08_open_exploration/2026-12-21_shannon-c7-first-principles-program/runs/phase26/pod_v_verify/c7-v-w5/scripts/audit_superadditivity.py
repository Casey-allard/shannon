import json,math,numpy as np
D='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase26/pod_e_entropy/members/c7-e-w3/outputs/01_superadditivity_test.json'
d=json.load(open(D)); u=1/(2*math.cos(math.pi/7)); ln=math.log(1/u)
def M7(s=1.0):
 m=np.eye(7)
 for i in range(7): m[i,(i+1)%7]=s;m[i,(i-1)%7]=s
 return m
def Wn(n): return np.kron(M7(u),M7(u)) if n==2 else M7(u)
def An(n):
 A1=np.zeros((7,7))
 for i in range(7): A1[i,(i+1)%7]=A1[i,(i-1)%7]=1
 return np.kron(A1,np.ones((7,7)))+np.kron(np.ones((7,7)),A1) if n==2 else A1
def evalu(p,n):
 p=np.asarray(p,float);p=p/p.sum(); W=Wn(n);A=An(n);m=p@W@p; den=p*W[:,]; Ea=np.sum(W*A*p[:,None]*p[None,:])/m; target=Ea*ln
 EC=np.zeros(n); R2=0
 for x in range(7**n):
  if p[x]<=0:continue
  K=(p*W[x]/m).reshape((7,)*n)
  masses=[K.sum(axis=tuple(range(i,n))) if i<n else K for i in range(n+1)]
  for i in range(n):
   mi=np.asarray(masses[i]).reshape(-1); mi1=np.asarray(masses[i+1]).reshape(-1,7)
   for pre in range(len(mi)):
    if mi[pre]>1e-300:
     q=mi1[pre]/mi[pre]; c=(q*q).sum(); EC[i]+=p[x]*mi[pre]*c; R2+=p[x]*mi[pre]*(-math.log(c))
 return float(-np.log(EC).sum()-target),float(R2-target),EC.tolist(),target,m
def delta(p):
 a=evalu(p,2); wm=0; sl=[]
 for a0 in range(7):
  sub=np.asarray(p).reshape(7,7)[a0]; w=sub.sum(); sl.append(float(w))
  if w>1e-300: wm+=w*evalu(sub/w,1)[0]
 return a[0],wm,a[0]-wm,sl,a[1]
print('u1',u,'ln1u',ln)
for key in ['worst_sparse','worst']:
 p=d[key]['p']; r,wm,dl,sl,R2=delta(p); print('===',key,'saved delta',d[key]['delta'],'saved RJ',d[key]['RJ'],'saved weighted',d[key]['weighted']); print('INDEP RJ',r,'weighted',wm,'delta',dl,'R2',R2,'masssum',sum(p),'slice masses',sl); print('support',[(i,round(float(x),10)) for i,x in enumerate(p) if x>1e-12])
p=d['worst_negative_RJ']['p']; r,wm,dl,sl,R2=delta(p); print('=== worst_negative saved R_J',d['worst_negative_RJ']['R_J'],'saved R2',d['worst_negative_RJ']['R2']); print('INDEP RJ',r,'R2',R2,'target',evalu(p,2)[3],'delta',dl,'masssum',sum(p)); print('support',[(i,round(float(x),8)) for i,x in enumerate(p) if x>1e-10])
# n1 min on random samples fresh
rng=np.random.default_rng(7); mn=1e9; neg=0
for k in range(2000):
 aa=rng.choice([.01,.05,.2,1.,5.]); p=rng.dirichlet(np.ones(7)*aa); r=evalu(p,1)[0]; mn=min(mn,r); neg+=r< -1e-12
print('fresh n1 2000 samples min R_J',mn,'neg<-1e-12',neg)
# n2 fresh 200 arbitrary Dirichlet violations
viol=0; mind=1e9; mnr=1e9
for k in range(200):
 aa=rng.choice([.01,.05,.2,1.,5.]); p=rng.dirichlet(np.ones(49)*aa); r,wm,dl,sl,R2=delta(p); viol+=dl<-1e-9; mind=min(mind,dl); mnr=min(mnr,r)
print('fresh n2 200 Dirichlet: violations',viol,'min delta',mind,'min RJ',mnr)
