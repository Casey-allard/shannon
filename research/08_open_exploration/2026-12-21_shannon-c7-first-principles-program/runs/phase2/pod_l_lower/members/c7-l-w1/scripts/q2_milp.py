import itertools, math, json, time, sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from qh_common import *
B=B_LINES[0]; S0set=S0(B); verts=verts2(); idx={v:i for i,v in enumerate(verts)}
# vertices of Q^2 indexed a*49+b
def q2_index(a,b): return a*49+b
# neighbor lists of Q^2 as sets
S0l=sorted(S0set)
# allowed vertices nonadjacent to 0=(0,0),(0,0)
allowed=[]
for a in range(49):
    for b in range(49):
        if a==0 and b==0: continue
        da=((verts[a][0])%7,(verts[a][1])%7)
        db=((verts[b][0])%7,(verts[b][1])%7)
        if not (da in S0set and db in S0set):
            allowed.append(a*49+b)
print("allowed size",len(allowed),flush=True)
pos={v:i for i,v in enumerate(allowed)}
D=len(allowed)
# edges among allowed: u=(a,b),v=(c,d) adjacent iff diff_a in S0 and diff_b in S0
rows=[]; cols=[]
E=0
for i,vi in enumerate(allowed):
    a,b=divmod(vi,49)
    for da in S0l:
        na=idx[((verts[a][0]+da[0])%7,(verts[a][1]+da[1])%7)]
        for db in S0l:
            nb=idx[((verts[b][0]+db[0])%7,(verts[b][1]+db[1])%7)]
            v=na*49+nb
            j=pos.get(v)
            if j is not None and j>i:
                rows.append(i); cols.append(j); E+=1
                rows.append(j); cols.append(i)
print("allowed induced edges",E,"nonzeros",len(rows),flush=True)
A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(E,D)).tocsr()
cons=LinearConstraint(A,-np.inf*np.ones(E),np.ones(E))
t=time.time()
res=milp(c=-np.ones(D), integrality=np.ones(D), bounds=Bounds(0,1), constraints=cons,
         options={'mip_rel_gap':0.0,'time_limit':300.0,'presolve':True,'disp':False})
dt=time.time()-t
print("status",res.status,res.message,"time",round(dt,1),flush=True)
print("fun",res.fun,"mip_dual_bound",getattr(res,'mip_dual_bound',None),"mip_gap",getattr(res,'mip_gap',None),"nodes",getattr(res,'mip_node_count',None),flush=True)
sol=None
if res.x is not None:
    sel=[0]+[allowed[i] for i in range(D) if res.x[i]>0.5]
    sol=sel
    print("incumbent total size",len(sel),flush=True)
with open('outputs/q2_milp.json','w') as f: json.dump({'status':int(res.status),'message':res.message,'fun':None if res.fun is None else float(res.fun),'dual_bound':None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound),'mip_gap':getattr(res,'mip_gap',None),'nodes':getattr(res,'mip_node_count',None),'time':dt,'allowed':D,'edges':E,'solution':sol},f,indent=1)
