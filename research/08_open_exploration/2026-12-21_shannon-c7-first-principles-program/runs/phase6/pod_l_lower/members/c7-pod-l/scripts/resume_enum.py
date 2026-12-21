"""Resume exhaustive Aut(Q)-orbit enumeration of size-22 row-fibre patterns m in {0,1,2}^49, sum22, m0>=1."""
import json,time,sys,os
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import vstack,csr_matrix
from build_cuts import build, orbit_images, base_matrices, cut_for
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
S,V,idx,maxc,cliques,perms=build()
print("cliques",len(cliques),"perms",len(perms),flush=True)
Abase,lbbase,ub_base=base_matrices(cliques)
# load known + discovered
known=[]
with open('outputs/known_orbits75.json') as f: known=json.load(f)['reps']
disc_path='outputs/discovered.json'
disc=[]
if os.path.exists(disc_path):
    with open(disc_path) as f: disc=json.load(f)['orbits']
allm=known+disc
# build cuts for all images
rows=[];ubs=[];t0=time.time();ncut=0
for m in allm:
    for (u,w) in orbit_images(m,perms):
        r,b=cut_for(list(u),list(w)); rows.append(r); ubs.append(b); ncut+=1
print("cuts",ncut,"known orbits",len(allm),"build",round(time.time()-t0,1),flush=True)
Aall=vstack([Abase,csr_matrix(np.array(rows))]) if rows else Abase
lb=np.concatenate([lbbase,-np.inf*np.ones(len(rows))]); ub=np.concatenate([ub_base,np.array(ubs)])
bounds=Bounds(np.zeros(98),np.ones(98)); bounds.lb[0]=1.0; bounds.ub[0]=1.0
t=time.time(); res=milp(c=np.zeros(98),integrality=np.ones(98),bounds=bounds,constraints=[LinearConstraint(Aall,lb,ub)],options={"time_limit":int(sys.argv[1]) if len(sys.argv)>1 else 600,"mip_rel_gap":0.0})
print("MILP status",res.status,str(res.message)[:120],"time",round(time.time()-t,1),flush=True)
out={"status":int(res.status)}
if res.x is not None:
    z=np.round(res.x).astype(int)
    m=[int(z[i]+z[49+i]) for i in range(49)]
    out["m"]=m
    print("next m",m,"sum",sum(m),"hist",{k:m.count(k) for k in set(m)},flush=True)
else:
    out["infeasible"]=bool(res.status==2)
with open('outputs/last_milp.json','w') as f: json.dump(out,f,indent=1)
