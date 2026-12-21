"""Exact alpha of 343-vertex quotient graph qH_orbit{k}.json via MILP fixing 0."""
import json,sys,time,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import coo_matrix
k=int(sys.argv[1]); tlim=float(sys.argv[2]) if len(sys.argv)>2 else 120.0
with open(f'outputs/qH_orbit{k}.json') as f: g=json.load(f)
n=343; E=g['edges']; av=set([0])
# neighbors of 0
nbr0={j for i,j in E if i==0}|{i for i,j in E if j==0}
allowed=[v for v in range(n) if v!=0 and v not in nbr0]
pos={v:i for i,v in enumerate(allowed)}; D=len(allowed)
# induced edges among allowed
rows=[];cols=[];e=0
for i,j in E:
    if i in pos and j in pos:
        rows += [e,e]; cols += [pos[i],pos[j]]; e+=1
A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(e,D)).tocsr()
print('k',k,'degree',len(g['S']),'allowed',D,'edges_in',e,flush=True)
t=time.time()
res=milp(c=-np.ones(D),integrality=np.ones(D),bounds=Bounds(0,1),constraints=LinearConstraint(A,-np.inf*np.ones(e),np.ones(e)),options={'mip_rel_gap':0.0,'time_limit':tlim,'presolve':True})
dt=time.time()-t
print('status',res.status,res.message,'time',round(dt,1),'fun',res.fun,'dual',getattr(res,'mip_dual_bound',None),'gap',getattr(res,'mip_gap',None),'nodes',getattr(res,'mip_node_count',None),flush=True)
sol=None
if res.x is not None:
    sel=[allowed[i] for i in range(D) if res.x[i]>0.5]
    sol=[0]+sel; print('incumbent total alpha >=',len(sol),flush=True)
with open(f'outputs/alpha_q4_type{k}.json','w') as f: json.dump({'orbit':k,'status':int(res.status),'message':res.message,'time':dt,'fun':None if res.fun is None else float(res.fun),'dual_bound':None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound),'gap':getattr(res,'mip_gap',None),'nodes':getattr(res,'mip_node_count',None),'D':D,'edges_in':e,'solution':sol},f,indent=1)
