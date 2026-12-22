#!/usr/bin/env python3
"""Own H-periodic quotient evaluator for n9 C1 K and rays from delta0."""
import itertools,math,time
import numpy as np
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln1u=math.log(1/u)
K=np.array([[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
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
by_s=[[] for _ in range(343)]; Wsum=np.zeros(343); cnt=np.zeros(343,dtype=int); D0=[]
for off in itertools.product((0,1,-1),repeat=9):
 vec=np.array(off,dtype=np.int64)%7; sy=(K@vec)%7; code=int(sy[0]*49+sy[1]*7+sy[2]); wt=sum(1 for x in off if x!=0); w=u**wt
 by_s[code].append((off,float(w))); Wsum[code]+=w; cnt[code]+=1
 if code==0:D0.append((off,float(w)))
Z0=float(Wsum.mean())
def shift_q(q,t):
 t0=t//49; t1=(t//7)%7; t2=t%7; qt=np.zeros(343)
 for s in range(343):
  s0=s//49; s1=(s//7)%7; s2=s%7
  qt[((t0+s0)%7)*49+((t1+s1)%7)*7+((t2+s2)%7)]=q[s]
 return qt
def eval_cond(qt):
 Z=float((qt*Wsum).sum()); items=[]
 for s,val in enumerate(qt):
  if val>1e-18:
   for off,w in by_s[s]:items.append((off,w*float(val)))
 n=9; EC=np.zeros(n); EL=np.zeros(n); EP=np.zeros(n)
 def rec(its,depth,den):
  groups={}
  for d,w in its:
   z=d[depth]; groups[z]=groups.get(z,0.0)+w
  mass=den/Z; qz=[v/den for v in groups.values()]
  C=sum(v*v for v in qz); H=-sum(v*math.log(v) for v in qz if v>0); ph=phi(C)
  EC[depth]+=mass*C; EL[depth]+=mass*(-math.log(C)); EP[depth]+=mass*ph
  if depth==n-1:return
  for z,v in groups.items():rec([(d,w) for d,w in its if d[depth]==z],depth+1,v)
 rec(items,0,Z)
 Ea=sum(w*sum(1 for x in d if x!=0) for d,w in items)/Z
 return {'Z':Z,'EC':EC,'EL':EL,'EP':EP,'Ea':Ea,'target':Ea*ln1u}
def eval_q(q,ret_cond=False):
 q=np.asarray(q,float); active=[t for t in range(343) if q[t]>1e-16]
 ECg=np.zeros(9); ELg=np.zeros(9); EPg=np.zeros(9); targetg=0.0; Eag=0.0
 for t in active:
  r=eval_cond(shift_q(q,t)); w=float(q[t]); ECg+=w*r['EC']; ELg+=w*r['EL']; EPg+=w*r['EP']; targetg+=w*r['target']; Eag+=w*r['Ea']
 out={'R_phi':float(EPg.sum()-targetg),'R2':float(ELg.sum()-targetg),'EC':ECg.tolist(),'target':float(targetg),'Ea':float(Eag),'Ephi':float(EPg.sum())}
 if ret_cond:out['cond']=r
 return out
if __name__=='__main__':
 t0=time.time(); b=eval_q(np.eye(343)[0],ret_cond=True); print('baseline time',time.time()-t0,b); print('EC',b['EC']);
 g=1
 for tt in [1e-3,1e-4]:
  t0=time.time(); q=np.zeros(343); q[0]=1-tt; q[g]=tt; r=eval_q(q); print('ray t',tt,'time',time.time()-t0,r['R_phi'],r['R2'],r['EC'][:5],r['EC'][5:])
