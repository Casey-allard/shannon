import json, time, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
with open('outputs/q2_meta.json') as f: meta=json.load(f)
with open('outputs/qh_cliques_aut.json') as f: cl=json.load(f)
allowed=meta['allowed']; D=len(allowed)
with open('outputs/q2_sub_conflict_edges.txt') as f:
    edges=[tuple(map(int,l.split())) for l in f if l.strip()]
print("D",D,"conflict edges",len(edges),"cliques",len(cl['cliques']),flush=True)
rows=[];cols=[];vals=[];r=0
# conflict constraints both entries
for i,j in edges:
    rows += [r,r]; cols += [i,j]; vals += [1.0,1.0]; r+=1
# row/col clique constraints
cliques=cl['cliques']
for C in cliques:
    Cset=set(C)
    # row clique: sum over allowed with x in C <= 4 - 1_{0 in C}
    for g,v in enumerate(allowed):
        a,b=divmod(v,49)
        if a in Cset:
            rows.append(r); cols.append(g); vals.append(1.0)
    r+=1
for C in cliques:
    Cset=set(C)
    for g,v in enumerate(allowed):
        a,b=divmod(v,49)
        if b in Cset:
            rows.append(r); cols.append(g); vals.append(1.0)
    r+=1
A=coo_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,D)).tocsr()
lb=-np.inf*np.ones(r); ub=np.ones(r)
# first len(edges) conflict ub=1; remaining clique ub
ne=len(edges); ub[:ne]=1.0
idx=ne
for C in cliques:
    ub[idx]=4.0-(1.0 if 0 in set(C) else 0.0); idx+=1
for C in cliques:
    ub[idx]=4.0-(1.0 if 0 in set(C) else 0.0); idx+=1
# valid objective cut: know independent set of size20 in G' (total21)
A2=coo_matrix((np.ones(D),(np.zeros(D,dtype=int),np.arange(D))),shape=(1,D)).tocsr()
Aall=__import__('scipy.sparse',fromlist=['vstack']).vstack([A,A2],format='csr')
lball=np.concatenate([lb,[20.0]]); uball=np.concatenate([ub,[np.inf]])
print("constraints",Aall.shape,"nonzeros",Aall.nnz,"clique rhs",ub[ne:ne+4],flush=True)
t=time.time()
res=milp(c=-np.ones(D),integrality=np.ones(D),bounds=Bounds(0,1),constraints=LinearConstraint(Aall,lball,uball),
         options={'mip_rel_gap':0.0,'time_limit':180.0,'presolve':True,'disp':False})
dt=time.time()-t
print("status",res.status,res.message,"time",round(dt,1),flush=True)
print("fun",res.fun,"dual",getattr(res,'mip_dual_bound',None),"gap",getattr(res,'mip_gap',None),"nodes",getattr(res,'mip_node_count',None),flush=True)
sol=[]
if res.x is not None:
    sel=[allowed[g] for g in range(D) if res.x[g]>0.5]
    print("selected allowed count",len(sel),"total with0",len(sel)+1,flush=True)
    sol=[0]+sel
with open('outputs/q2_ilp.json','w') as f:
    json.dump({'status':int(res.status),'message':res.message,'fun':None if res.fun is None else float(res.fun),
      'mip_dual_bound':None if getattr(res,'mip_dual_bound',None) is None else float(res.mip_dual_bound),
      'mip_gap':getattr(res,'mip_gap',None),'nodes':getattr(res,'mip_node_count',None),'time':dt,
      'D':D,'conflict_edges':len(edges),'cliques':len(cliques),'solution_Q2_indices':sol},f,indent=1)
