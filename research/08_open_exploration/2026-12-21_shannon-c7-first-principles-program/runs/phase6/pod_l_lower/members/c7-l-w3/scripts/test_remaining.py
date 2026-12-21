import itertools,json,os,time
import numpy as np, scipy.sparse as sp
from scipy.optimize import milp,linprog,LinearConstraint,Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
P5W3=os.path.join(ROOT,'runs/phase5/pod_l_lower/members/c7-l-w3/outputs'); P5W1=os.path.join(ROOT,'runs/phase5/pod_l_lower/members/c7-l-w1/outputs')
p=7;n=49;B=(1,2,3);red=lambda x:((x[1]-x[0]*B[1])%p,(x[2]-x[0]*B[2])%p)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}
V=list(itertools.product(range(p),repeat=2));vid={v:i for i,v in enumerate(V)}
adjmask=[]
for i,v in enumerate(V):
 m=0
 for j,w in enumerate(V):
  if i!=j and ((w[0]-v[0])%7,(w[1]-v[1])%7) in S:m|=1<<j
 adjmask.append(m)
cl=[]
def bk(R,Pm,X):
 if Pm==0 and X==0:cl.append(R);return
 u=(Pm|X).bit_length()-1 if (Pm|X) else -1
 cand=Pm&~adjmask[u] if u>=0 else Pm
 while cand:
  vb=cand&-cand;v=vb.bit_length()-1
  bk(R|vb,Pm&adjmask[v],X&adjmask[v]);Pm&=~vb;X|=vb;cand&=~vb
bk(0,(1<<n)-1,0)
Acl=np.array([[1.0 if c>>i&1 else 0.0 for i in range(n)] for c in cl]); Acl2=sp.csr_matrix(np.hstack([Acl,Acl]))
A_le=sp.hstack([sp.csr_matrix(-np.eye(n)),sp.csr_matrix(np.eye(n))])
A_ub0=sp.vstack([Acl2,A_le]); b_ub0=np.concatenate([4*np.ones(len(cl)),np.zeros(n)])
Aeq=sp.csr_matrix(np.hstack([np.ones((1,n)),np.ones((1,n))])); beq=np.array([22.0])
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%7==0:continue
    if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S):mats.append((a,b,c,d))
perms=[]
for A in mats:
 for t in V:
  perms.append([vid[((A[0]*V[i][0]+A[1]*V[i][1]+t[0])%7,(A[2]*V[i][0]+A[3]*V[i][1]+t[1])%7)] for i in range(n)])
def orbit_members(m):
 um=[1 if x>=1 else 0 for x in m];wm=[1 if x>=2 else 0 for x in m];out=set()
 for perm in perms:
  uu=[0]*n;ww=[0]*n
  for i in range(n):
   if um[i]:uu[perm[i]]=1
   if wm[i]:ww[perm[i]]=1
  out.add((tuple(uu),tuple(ww)))
 return out
prog=json.load(open(os.path.join(OUT,'m22_resume_progress.json')))
orbs=prog['orbits']
print('num known orbits in progress',len(orbs))
seen=set()
for o in orbs: seen|=orbit_members(o['m'])
rows=[];ubs=[]
for (uu,ww) in seen:
 if uu[0]==0:continue
 ones=[i for i in range(n) if uu[i]]+[n+i for i in range(n) if ww[i]]
 zeros=[i for i in range(n) if not uu[i]]+[n+i for i in range(n) if not ww[i]]
 row=np.zeros(2*n)
 for i in ones:row[i]=1
 for i in zeros:row[i]=-1
 rows.append(row);ubs.append(len(ones)-1)
A=sp.vstack([A_ub0,sp.csr_matrix(np.array(rows))]); b=np.concatenate([b_ub0,np.array(ubs)])
lb=np.zeros(2*n);ub=np.ones(2*n);lb[0]=1;ub[0]=1
print('cuts',len(rows))
# LP relaxation feasibility
reslp=linprog(c=np.zeros(2*n),A_ub=A,b_ub=b,A_eq=Aeq,b_eq=beq,bounds=list(zip(lb,ub)),method='highs')
print('LP status',reslp.status,reslp.message)
rng=np.random.default_rng(0)
for trial in range(3):
 c=rng.normal(size=2*n)
 t=time.time(); res=milp(c=c,integrality=np.ones(2*n),bounds=Bounds(lb,ub),constraints=[LinearConstraint(A,-np.inf,b),LinearConstraint(Aeq,beq,beq)],options={'time_limit':30,'mip_rel_gap':0.0})
 print('trial',trial,'status',res.status,res.message,'obj',res.fun,'has x',res.x is not None,'time',time.time()-t,flush=True)
 if res.x is not None:
  z=np.round(res.x).astype(int);m=[int(z[i]+z[n+i]) for i in range(n)];print('found m',m);break
