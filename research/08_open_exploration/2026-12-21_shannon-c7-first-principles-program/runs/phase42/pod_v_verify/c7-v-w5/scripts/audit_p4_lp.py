import numpy as np,math,json,os,time,itertools
from scipy.sparse import csr_matrix,kron
from scipy.optimize import linprog
Wdir=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u); N=7**4
W1=np.eye(7)
for i in range(7): W1[i,(i+1)%7]=W1[i,(i-1)%7]=u
R=W1[:5,:]
A=csr_matrix(R)
for _ in range(3): A=kron(A,csr_matrix(R),format='csr')
b=(theta**(-4))*np.ones(625)
Dlist=list(itertools.product([0,1,6],repeat=4)); wts=np.array([sum(1 for x in d if x!=0) for d in Dlist]); WD=np.array([u**int(w) for w in wts])
digits=np.array([[(i//(7**(3-j)))%7 for j in range(4)] for i in range(N)],dtype=int)
idx=np.array([sum(int((digits[i,j]+Dlist[k][j])%7)*7**(3-j) for j in range(4)) for i in range(N) for k in range(len(Dlist))],dtype=int).reshape(N,len(Dlist))
def phi(C):
 C=min(1.0,max(1/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); bb=1/mm+(1-pp)*d; aa=1/mm-pp*d
   if aa<-1e-12 or bb<-1e-12: continue
   aa=max(aa,0.0); bb=max(bb,0.0); H=-(k*bb*math.log(bb) if bb>0 else 0.0)
   if aa>0: H-=(mm-k)*aa*math.log(aa)
   best=min(best,H)
 return best
def ev(p):
 m=theta**(-4); supp=np.where(p>1e-12)[0]; EC=np.zeros(4); Eneg=np.zeros(4); Ephi=np.zeros(4); Ea=0.0; Cfull=0.0
 for x in supp:
  d=idx[x]; py=p[d]; mask=py>1e-300
  w=WD[mask]; q=py[mask]*w/m; tot=q.sum(); q=q/tot
  Ea+=p[x]*float(np.sum(q*wts[mask])); Cfull+=p[x]*float(np.sum(q*q))
  ydig=digits[d[mask]]
  for i in range(4):
   pref=(ydig[:,:i] @ (7**np.arange(i-1,-1,-1))).astype(int) if i>0 else np.zeros(len(q),dtype=int)
   gp={}
   for j in range(len(q)): gp.setdefault(int(pref[j]),{}); gp[int(pref[j])][int(ydig[j,i])]=gp[int(pref[j])].get(int(ydig[j,i]),0.0)+float(q[j])
   ec=en=ep=0.0
   for mp in gp.values():
    pr=np.array(list(mp.values())); t=float(pr.sum()); C=float(np.sum((pr/t)**2)); ec+=t*C; en+=t*(-math.log(C)); ep+=t*phi(C)
   EC[i]+=p[x]*ec; Eneg[i]+=p[x]*en; Ephi[i]+=p[x]*ep
 target=Ea*ln
 return {'support':int(len(supp)),'E_a':float(Ea),'m':m,'target':float(target),'C_full':float(Cfull),'EC':EC.tolist(),'R2':float(Eneg.sum()-target),'R_phi':float(Ephi.sum()-target),'R_J':float(-np.log(EC).sum()-target),'R_full':float(-math.log(Cfull)-target)}
out={}
rng=np.random.default_rng(20270805)
for s in range(2):
 c=rng.normal(size=N); t=time.time(); res=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':25}); p=res.x
 rec={'trial':s,'success':bool(res.success),'status':int(res.status),'message':res.message,'fun':float(res.fun) if res.fun is not None else None,'time':time.time()-t,'maxres':float(np.max(np.abs(A.dot(p)-b))),'minp':float(p.min()),'sum':float(p.sum())}
 rec.update(ev(p)); out[str(s)]=rec; print(json.dumps(rec,indent=1))
with open(os.path.join(Wdir,'outputs','audit_p4_lp.json'),'w') as f: json.dump(out,f,indent=1)
