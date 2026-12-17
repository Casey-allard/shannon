import itertools, math, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds

Q=7
V=list(itertools.product(range(7),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%7 for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
def cosrow(xi): return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])

import importlib.util as iu
spec=iu.spec_from_file_location("pc2","p1_cpsat_pc2.py"); pc2=iu.module_from_spec(spec); spec.loader.exec_module(pc2)
e1v=2*math.cos(2*math.pi/7); e2v=2*math.cos(4*math.pi/7)
# allowed T values = e1 of count triple /2 (since e-vec doubles)
def Tvals_for(M):
    Tset=pc2.triple_set(M)
    return sorted(set(round((t[0][0]+t[1][0]+t[2][0])/2 + ((t[0][1]+t[1][1]+t[2][1])/2)*e1v + ((t[0][2]+t[1][2]+t[2][2])/2)*e2v) for t in Tset))

def solve_e1restrict(M, allow):
    K=len(allow); nv=24+8*K
    # vars: a(24) then y[i,k]
    rows=[]; lbs=[]; ubs=[]
    # ahat>=0 for all xi: 1+cosrow(xi).a >=0
    for xi in V:
        r=np.zeros(nv); r[:24]=cosrow(xi); rows.append(r); lbs.append(-1); ubs.append(np.inf)
    for j in Dr:
        r=np.zeros(nv); r[j]=1; rows.append(r); lbs.append(0); ubs.append(0)
    r=np.zeros(nv); r[:24]=2; rows.append(r); lbs.append(M-1); ubs.append(M-1)
    for i,xi in enumerate(reps):
        # T_i - sum allow[k] y_ik = 0 ; T_i = M*(3 + sum_r cosrow(r xi).a)
        r=np.zeros(nv); r[:24]=-M*sum(cosrow(tuple((k*t)%7 for t in xi)) for k in (1,2,4)); r[24+i*K:24+(i+1)*K]=allow
        rows.append(r); lbs.append(3*M); ubs.append(3*M)
        r=np.zeros(nv); r[24+i*K:24+(i+1)*K]=1; rows.append(r); lbs.append(1); ubs.append(1)
    A=np.array(rows)
    integ=np.zeros(nv); integ[24:]=1
    lbv=np.r_[np.zeros(24), np.zeros(8*K)]; ubv=np.r_[np.ones(24), np.ones(8*K)]
    res=milp(np.zeros(nv), constraints=LinearConstraint(A,np.array(lbs),np.array(ubs)), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":300})
    print("M",M,"e1-restricted MILP status",res.status,str(res.message)[:100],flush=True)
    if res.x is not None:
        a=res.x[:24]; print(" a=",np.round(a,4))
        return a
    return None

if __name__=="__main__":
    for M in (11,10):
        TV=Tvals_for(M); print("M",M,"#allowed",len(TV),"min",TV[:5], "type", type(TV[0]))
        solve_e1restrict(M, TV)