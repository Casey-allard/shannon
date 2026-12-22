import numpy as np, math, itertools, time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix,kron
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); n=4; N=7**n
A7=np.zeros((7,7)); A7[np.arange(7),(np.arange(7)+1)%7]=1; A7[np.arange(7),(np.arange(7)-1)%7]=1
W1=np.eye(7)+u*A7; R=W1[:5,:]
A=csr_matrix(R)
for _ in range(n-1): A=kron(A,csr_matrix(R),format='csr')
b=theta**(-n)*np.ones(5**n)
print("u theta",u,theta,"A",A.shape,A.nnz,"b",b[0],"rank",np.linalg.matrix_rank(A.toarray()) if False else "structural625")
def phi(C):
 if C>=1: return 0.0
 if C<=1/7: return math.log(7)
 best=1e9
 for m in range(2,8):
  mu=1/m; V=C-1/m
  if V<-1e-14: continue
  for k in range(1,m):
   db=math.sqrt(max(0,V)*(m-k)/(k*m)); da=math.sqrt(max(0,V)*k/((m-k)*m)); bb=mu+db; aa=mu-da
   if aa<-1e-9: continue
   aa=max(1e-300,aa); bb=max(1e-300,bb); ent=-k*bb*math.log(bb)-(m-k)*aa*math.log(aa); best=min(best,ent)
 return best
def evalp(p):
 p=np.asarray(p,float); p=p/p.sum()
 def Wapply(x):
  x=x.reshape((7,)*n)
  for ax in range(n):
   x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
  return x.ravel()
 Wp=Wapply(p); m=float(p@Wp); resid=float(np.max(np.abs(A.dot(p)-b)))
 # direct E[a]
 offsets=list(itertools.product((0,1,6),repeat=n)); wts=[u**sum(1 for t in d if t!=0) for d in offsets]; aw=[sum(1 for t in d if t!=0) for d in offsets]
 S=np.where(p>1e-14)[0]; coords=[]
 for idx in S:
  t=int(idx); c=[0]*n
  for j in range(n-1,-1,-1): c[j]=t%7; t//=7
  coords.append(c)
 Ea=0.0; Eneg=0.0; Ephi=0.0; EC=[0.0]*n
 for xi,idx in enumerate(S):
  xc=coords[xi]; leaves=[]
  for d,w,a in zip(offsets,wts,aw):
   yc=tuple((xc[j]+d[j])%7 for j in range(n)); code=0
   for v in yc: code=code*7+v
   py=p[code]
   if py>1e-14: leaves.append((d,w*py,py,a))
  z=sum(w for d,w,py,a in leaves); Ea+=float(p[idx])*sum(w*a for d,w,py,a in leaves)/z
  # row distribution normalized weights w*py/z; C_i via prefix groups; expected over row conditional = sums weight/z
  def rec(pref,idxs,prob):
   nonlocal Eneg,Ephi
   dct={}
   for j in idxs: dct.setdefault(leaves[j][0][len(pref)],[]).append(j)
   ws={a:sum(leaves[j][1] for j in js) for a,js in dct.items()}; tot=sum(ws.values()); C=sum((ww/tot)**2 for ww in ws.values())
   EC[len(pref)]+=prob*C; Eneg+=prob*(-math.log(C)); Ephi+=prob*phi(round(C,15))
   if len(pref)+1<n:
    for a,js in dct.items(): rec(pref+(a,),js,prob*ws[a]/tot)
  # probability over x at row start is p[idx]; rec prefixes conditional; Eneg sums over i already via prob unconditional prefix
  rec((),list(range(len(leaves))),float(p[idx]))
 target=Ea*math.log(1/u); R2=Eneg-target; Rph=Ephi-target; RJ=sum(-math.log(x) for x in EC)-target
 return dict(m=m,resid=resid,Ea=Ea,target=target,Eneg=Eneg,Ephi=Ephi,EC=EC,R2=R2,Rphi=Rph,RJ=RJ,support=len(S),minp=float(min(p)),sum=float(sum(p)))
rng=np.random.default_rng(20270805)
t=time.time(); c=rng.standard_normal(N); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs'); print("solve",res.status,res.success,res.message,"fun",res.fun,"wall",time.time()-t,"support",int(np.sum(res.x>1e-10)))
ev=evalp(res.x); print(ev)
