import itertools, numpy as np, time, json
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from collections import defaultdict
import importlib.util as iu
spec=iu.spec_from_file_location("p3","p3_idel3_lp.py")
p3=iu.module_from_spec(spec); spec.loader.exec_module(p3)
allt=p3.allt; orbit_id=p3.orbit_id; var_of=p3.var_of; nz=p3.nz; reps=p3.reps; repidx=p3.repidx

# load symmetric 35 N
f35={(0,0,0):35,(0,0,1):0,(0,0,2):11,(0,0,3):6,(0,1,1):0,(0,1,2):6,(0,1,3):1,(0,2,2):6,(0,2,3):3,(0,3,3):2,(1,1,1):0,(1,1,2):2,(1,1,3):3,(1,2,2):4,(1,2,3):5,(1,3,3):4,(2,2,2):6,(2,2,3):1,(2,3,3):4,(3,3,3):4}
f34={(0,0,0):34,(0,0,1):0,(0,0,2):12,(0,0,3):1,(0,1,1):0,(0,1,2):4,(0,1,3):3,(0,2,2):6,(0,2,3):2,(0,3,3):5,(1,1,1):0,(1,1,2):3,(1,1,3):3,(1,2,2):4,(1,2,3):4,(1,3,3):2,(2,2,2):4,(2,2,3):2,(2,3,3):5,(3,3,3):2}
absv=lambda t: tuple(sorted(min(x,7-x) for x in t))

def fixed_N_lp(f):
    M=f[(0,0,0)]
    Nvec=np.array([f[absv(t)] for t in reps],float)
    rows=[];cols=[];vals=[];rhs=[];r=0
    def addrow(c,b):
        nonlocal r
        for k,v in c.items(): rows.append(r);cols.append(k);vals.append(v)
        rhs.append(b); r+=1
    for d in allt:
        c=defaultdict(float)
        for e in allt:
            oid=orbit_id[(d,e)]
            if oid in var_of: c[var_of[oid]]+=1.0
        if d==(0,0,0):
            addrow(c, M*M)
        elif d in repidx:
            addrow(c, M*Nvec[repidx[d]])
        else:
            addrow(c, 0)
    for d in allt:
        if d==(0,0,0): continue
        for e in ((0,0,0), d):
            oid=orbit_id[(d,e)]
            if oid in var_of:
                c={var_of[oid]:1.0}
                addrow(c, float(Nvec[repidx[d]]) if d in repidx else 0.0)
    Aeq=csr_matrix((vals,(rows,cols)),shape=(r,nz))
    beq=np.array(rhs,float)
    res=linprog(np.zeros(nz), A_eq=Aeq, b_eq=beq, bounds=[(0,None)]*nz, method="highs")
    print("fixed N M=",M,"LP status",res.status,res.message[:80],flush=True)
    if res.success:
        x=res.x
        print("  N3 fractional? min frac dist",np.min(np.abs(x-np.round(x))), "max",x.max(), "sum",x.sum())
        return x
    return None

if __name__=="__main__":
    x35=fixed_N_lp(f35)
    x34=fixed_N_lp(f34)
