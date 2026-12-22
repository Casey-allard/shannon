#!/usr/bin/env python3
import sys,time,json,math
sys.path.insert(0,'scripts')
from ray_eval import eval_q,theta,u
import numpy as np
base=eval_q(np.eye(343)[0]); R0=base['R_phi']; print('R0',R0,'R2_0',base['R2'])
def ray(g,t):
 q=np.zeros(343); q[0]=1-t; q[g]=t; return eval_q(q)
# boundary h study all rays
res={}
hs=[1e-2,1e-3,1e-4,1e-5]
for h in hs:
 vals=[]; t0=time.time()
 for g in range(1,343):
  Rh=ray(g,h)['R_phi']; R2h=ray(g,2*h)['R_phi']
  D1=(Rh-R0)/h; D2=(R2h-2*Rh+R0)/(h*h)
  vals.append((g,D1,D2,Rh,R2h))
 res[h]=vals
 print('h',h,'time',round(time.time()-t0,2),'D1 range',min(v[1] for v in vals),max(v[1] for v in vals),'D2 min/max',min(v[2] for v in vals),max(v[2] for v in vals),'negD2 count',sum(1 for v in vals if v[2]<0),'Rh<R0 count',sum(1 for v in vals if v[3]<R0),flush=True)
# report select h trends
for g in [1,2,3,4,5,6,7,8,9]:
 row=[]
 for h in hs:
  v=next(x for x in res[h] if x[0]==g); row.append((h,round(v[1],4),round(v[2],4),v[3]))
 print('RAY',g,row)
# min Rphi over rays per h
for h in hs:
 v=min(res[h],key=lambda x:x[3]); print('min Rh h',h,v)
# interior at t=.05,.1,.25,.5: D2 centered all rays, h=1e-4 maybe and check min Rphi profiles
for t in [0.01,0.05,0.1,0.25,0.5]:
 h=1e-4; vals=[]; t0=time.time()
 for g in range(1,343):
  Rm=ray(g,t-h)['R_phi']; Rp=ray(g,t+h)['R_phi']; Rc=ray(g,t)['R_phi']
  D1=(Rp-Rm)/(2*h); D2=(Rp-2*Rc+Rm)/(h*h); vals.append((g,D1,D2,Rc))
 print('interior t',t,'time',round(time.time()-t0,2),'minR',min(v[3] for v in vals),'which',min(vals,key=lambda x:x[3])[0],'D2<0 count',sum(1 for v in vals if v[2]<0),'D2 min',min(vals,key=lambda x:x[2]),'D2 max',max(v[2] for v in vals),flush=True)
 res['int'+str(t)]=vals
json.dump({'R0':R0,'hs':hs,'boundary':{str(h):res[h] for h in hs},'interior':{str(t):res['int'+str(t)] for t in [0.01,0.05,0.1,0.25,0.5]}},open('outputs/own_all342_probe.json','w'))
