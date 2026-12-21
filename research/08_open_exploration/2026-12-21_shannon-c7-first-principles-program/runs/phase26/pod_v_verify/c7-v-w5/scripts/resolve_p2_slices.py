import json,math,numpy as np
D='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
p=np.array(json.load(open(D+'/runs/phase6/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'))[0]['p'],float); p/=p.sum()
u=1/(2*math.cos(math.pi/7)); ln=math.log(1/u)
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
 p=np.asarray(p,float);p=p/p.sum(); W=Wn(n);A=An(n);m=p@W@p; Ea=np.sum(W*A*p[:,None]*p[None,:])/m; target=Ea*ln
 EC=np.zeros(n)
 for x in range(7**n):
  if p[x]<=0:continue
  K=(p*W[x]/m).reshape((7,)*n)
  masses=[K.sum(axis=tuple(range(i,n))) if i<n else K for i in range(n+1)]
  for i in range(n):
   mi=np.asarray(masses[i]).reshape(-1); mi1=np.asarray(masses[i+1]).reshape(-1,7)
   for pre in range(len(mi)):
    if mi[pre]>1e-300:
     q=mi1[pre]/mi[pre]; c=(q*q).sum(); EC[i]+=p[x]*mi[pre]*c
 return float(-np.log(EC).sum()-target),EC.tolist(),target,m
print('p2 total',evalu(p,2))
wm=0; ws=[]
for a in range(7):
 sub=p.reshape(7,7)[a]; w=sub.sum()
 if w>1e-300:
  r,ec,t,m=evalu(sub/w,1); wm+=w*r; ws.append((a,float(w),r,float(m),ec,t))
 else: ws.append((a,0.0,None,None,None,None))
print('weighted slice using evaluator',wm,'delta',evalu(p,2)[0]-wm)
for z in ws: print(z)
