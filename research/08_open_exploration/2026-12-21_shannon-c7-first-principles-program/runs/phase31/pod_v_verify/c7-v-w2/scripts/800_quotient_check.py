import itertools,math,json
import numpy as np
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u)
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
   d=math.sqrt(max(0,d2)); a=(1-k*(d))/m if False else (1-k*d)/m; b=a+d
   if a<-1e-12 or b>1+1e-12: continue
   a=max(a,0); b=min(b,1); H=0.0
   if b>0: H-=k*b*math.log(b)
   if a>0: H-=(m-k)*a*math.log(a)
   if H<best: best=H
 phi_cache[key]=best; return best
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)%7
T=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int64); wt=np.sum((T!=0),axis=1).astype(np.int64)
syn=(T@K.T)%7; code=syn[:,0]*49+syn[:,1]*7+syn[:,2]
W=np.array([u**int(w) for w in wt]); Wwt=W*wt
Zby=np.bincount(code,weights=W,minlength=343); cnt=np.bincount(code,minlength=343)
print("D9",len(T),"syndrome support",int((cnt>0).sum()),"counts minmax",int(cnt.min()),int(cnt.max()),"Z0 minmax",float(Zby.min()),float(Zby.max()))
# prefix arrays digits ternary mapping values0->0,1->1,6->2
dig=np.where(T==6,2,T).astype(np.int64); levels=[]
for i in range(9):
 pid=np.zeros(len(T),dtype=np.int64)
 for j in range(i): pid=pid*3+dig[:,j]
 levels.append((i,3**i,pid,dig[:,i]))
coords=np.array([(c//49,(c//7)%7,c%7) for c in range(343)],dtype=np.int64)
addidx=np.zeros((343,343),dtype=np.int64)
for s in range(343):
 s0,s1,s2=(s//49,(s//7)%7,s%7); addidx[s]=((coords[:,0]+s0)%7)*49+((coords[:,1]+s1)%7)*7+((coords[:,2]+s2)%7)
def eval_q(q,name=None,full=False):
 q=np.asarray(q,float); q=q/q.sum(); active=np.where(q>1e-14)[0]
 accR2=0.; accRphi=0.; accE=0.; accRJcap=0.; accCfull=0.; EC=[0.0]*9; Elog=[0.0]*9; Ephi=[0.0]*9
 for s in active:
  qs=q[s]; qt=q[addidx[s][code]]; Z=float(W@qt)
  if Z<=1e-300: continue
  E=float(Wwt@qt)/Z; w=W*qt
  ecrow=[]; elrow=[]; eprow=[]
  for i,npref,pid,sym in levels:
   pref=np.bincount(pid,weights=w,minlength=npref)
   symm=np.bincount(pid*3+sym,weights=w,minlength=npref*3).reshape(npref,3)
   C=np.zeros(npref); nz=pref>1e-300
   C[nz]=np.sum(symm[nz]**2,axis=1)/(pref[nz]**2)
   prob=pref[nz]/Z
   ecrow.append(float(np.sum(prob*C[nz]))); elrow.append(float(np.sum(prob*(-np.log(C[nz]))))); eprow.append(float(np.sum([pi*phi(ci) for pi,ci in zip(prob,C[nz])])))
  for i in range(9): EC[i]+=qs*ecrow[i]; Elog[i]+=qs*elrow[i]; Ephi[i]+=qs*eprow[i]
  accR2+=qs*sum(elrow); accRphi+=qs*sum(eprow); accE+=qs*E; accCfull+=qs*float(np.sum((qt*W)**2))/Z**2 # row Cfull = sum_d leafprob^2 = sum (qtW/Z)^2
 target=accE*math.log(1/u)
 R2=accR2-target; Rphi=accRphi-target; RJ=-sum(math.log(x) for x in EC)-target; Rfull=-math.log(accCfull)-target
 Hq=-sum(float(qs)*math.log(float(qs)) for qs in q if qs>1e-15); HL=Hq+6*math.log(7)-9*math.log(theta)
 if name: print(name,"active",len(active),"R2",R2,"Rphi",Rphi,"RJ",RJ,"Rfull",Rfull,"Ea",accE,"target",target,"Hq",Hq,"H-L",HL,"Cfull",accCfull)
 if full: return dict(R2=R2,Rphi=Rphi,RJ=RJ,Rfull=Rfull,Ea=accE,target=target,Hq=Hq,HL=HL,EC=EC,Cfull=accCfull)
 return R2,Rphi,RJ,Rfull
# vertices all343
vals=[eval_q([1.0 if i==s else 0.0 for i in range(343)],None) for s in range(343)]
print("vertices R2 minmax",min(v[0] for v in vals),max(v[0] for v in vals),"Rphi minmax",min(v[1] for v in vals),max(v[1] for v in vals),"RJ minmax",min(v[2] for v in vals),max(v[2] for v in vals),"Rfull minmax",min(v[3] for v in vals),max(v[3] for v in vals))
eval_q(np.ones(343)/343,"uniform q",full=True)
def mix(g,t):
 q=np.zeros(343); q[0]=1-t; c=g[0]*49+g[1]*7+g[2]; q[c]=t; return q
eval_q(mix((1,0,0),.5),"mix g=(1,0,0),t=.5",full=True)
eval_q(mix((3,5,6),.5),"mix g=(3,5,6),t=.5",full=True)
eval_q(mix((0,0,1),.9),"mix g=(0,0,1),t=.9",full=True)
eval_q(mix((1,0,2),.1),"mix g=(1,0,2),t=.1",full=True)
