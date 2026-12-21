"""Quick targeted n2 check: arbitrary R_J negative and slice Delta negative."""
import json,math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u=1.0/(2*math.cos(math.pi/7)); ln=math.log
def W1():
 W=np.zeros((7,7))
 for i in range(7): W[i,i]=1; W[i,(i+1)%7]=u; W[i,(i-1)%7]=u
 return W
W=W1(); W2=np.kron(W,W); N=49
D1=np.zeros((7,7))
for i in range(7): D1[i,(i+1)%7]=u; D1[i,(i-1)%7]=u
M1=np.kron(D1,W1())+np.kron(W1(),D1)
digs=np.array([[(x//7)%7,x%7] for x in range(N)],dtype=np.int8)
rows=[[(y,float(W2[x,y])) for y in range(N) if W2[x,y]!=0] for x in range(N)]
def ev(p):
 p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W2@p)); E=float(p@(M1@p))/m; Lam=E/2; target=2*Lam*ln(1/u); supp=np.where(p>1e-14)[0]; EC=np.zeros(2)
 for x in supp:
  px=float(p[x]); ent=[(y,float(p[y])*w) for y,w in rows[x] if p[y]>1e-14]; rs=sum(v for y,v in ent)
  if rs<=0: continue
  row=[(y,v/rs) for y,v in ent]
  def rec(i,pref,prob):
   groups={}
   for y,v in row:
    if i==0 or int(digs[y][0])==pref: groups[int(digs[y][i])]=groups.get(int(digs[y][i]),0.0)+v
   tot=sum(groups.values())
   if tot<=0: return
   C=sum((val/tot)**2 for val in groups.values()); EC[i]+=px*prob*C
   if i==0:
    for a,val in groups.items():
     if val>0: rec(1,a,val)
  rec(0,-1,1.0)
 RJ=float(-np.sum(np.log(EC))-target); z=1-EC; B2=float(np.sum(z+z*z/2)-target)
 return RJ,B2,EC,Lam,target,m
def ev1(p):
 p=np.maximum(np.asarray(p,float),0); p/=p.sum(); m=float(p@(W@p)); E=float(p@(D1@p))/m; Lam=E; target=Lam*ln(1/u); EC=float(np.sum(p*p))
 # n1: K rows; E C1 = sum_x p_x sum_y K_x(y)^2 = sum_x p_x (p_x/m)^2? compute direct
 EC1=0.0
 for x in range(7):
  if p[x]<=1e-15: continue
  row=[(y,p[y]*W[x,y]/m) for y in range(7) if W[x,y]!=0 and p[y]>1e-15]; s=sum(v for y,v in row)
  if s>0: EC1+=float(p[x])*sum((v/s)**2 for y,v in row)
 return float(-np.log(EC1)-target),EC1
def dlt(p):
 RJ,B2,EC,Lam,t,mm=ev(p); arr=np.asarray(p).reshape(7,7); sm=0.0
 for a in range(7):
  sl=arr[a]; w=float(sl.sum())
  if w>1e-15: sm+=w*ev1(sl/w)[0]
 return RJ-sm,RJ,sm,EC,Lam,t
rng=np.random.default_rng(777); bestRJ=(1e9,None); bestD=(1e9,None); negRJ=0; negD=0; eq=0; cnt=0
for t in range(4000):
 mode=t%5
 if mode==0: p=rng.dirichlet(np.ones(N)*float(rng.choice([.1,.3,.7,1,3,10])))
 elif mode==1:
  k=int(rng.integers(2,12)); supp=rng.choice(N,size=k,replace=False); p=np.zeros(N); p[supp]=rng.dirichlet(np.ones(k))
 elif mode==2:
  k=6; supp=rng.choice(N,size=k,replace=False); p=np.zeros(N); p[supp]=rng.dirichlet(np.ones(k)*float(rng.choice([.1,.3,1,3])))
 elif mode==3:
  x0=int(rng.integers(N)); eps=10**(-rng.uniform(0,7)); q=rng.dirichlet(np.ones(N)*float(rng.choice([.1,.5,1,3]))); p=(1-eps)*np.eye(N)[x0]+eps*q
 else:
  k=int(rng.integers(2,6)); idx=rng.choice(N,size=k,replace=False); w=rng.dirichlet(np.ones(k)); p=np.zeros(N); p[idx]=w
 D,RJ,sm,EC,Lam,target=dlt(p); cnt+=1
 if RJ<bestRJ[0]: bestRJ=(RJ,{"p":np.round(p,10).tolist(),"delta":D,"weighted":sm,"EC":EC.tolist(),"Lambda":Lam,"target":target,"support":int(np.sum(p>1e-14))})
 if D<bestD[0]: bestD=(D,{"R_J":RJ,"weighted":sm,"EC":EC.tolist(),"Lambda":Lam,"target":target,"support":int(np.sum(p>1e-14)),"p":np.round(p,10).tolist()})
 if RJ<0: negRJ+=1
 if D<0: negD+=1
 if abs(D)<1e-10: eq+=1
out={"count":cnt,"neg_RJ":negRJ,"neg_Delta":negD,"equality":eq,"best_RJ":bestRJ,"best_Delta":bestD}
(OUT/"02_n2_negative_check.json").write_text(json.dumps(out,indent=2))
print("count",cnt,"negRJ",negRJ,"negDelta",negD,"eq",eq)
print("bestRJ",bestRJ[0],bestRJ[1]["support"],bestRJ[1]["EC"],bestRJ[1]["Lambda"],bestRJ[1]["delta"])
print("bestDelta",bestD[0],bestD[1]["R_J"],bestD[1]["weighted"],bestD[1]["support"],bestD[1]["EC"])
