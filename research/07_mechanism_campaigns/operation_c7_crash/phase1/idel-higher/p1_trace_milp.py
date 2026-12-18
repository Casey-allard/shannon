import itertools, math, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

V=list(itertools.product(range(7),repeat=2)); Dreps=[]
for d in V:
    if d==(0,0): continue
    nd=tuple((-x)%7 for x in d)
    if d<nd: Dreps.append(d)
Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
Dr=[j for j,d in enumerate(Dreps) if d in Dset]
reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]

def cosrow(xi):
    return np.array([2*math.cos(2*math.pi*(xi[0]*d[0]+xi[1]*d[1])/7) for d in Dreps])

def solve(M, force_positive=True, pint=0.018786):
    # variables: a_j(24) + T_i(8) + Q_i(8)
    N=24+16
    rows=[]; lb=[]; ub=[]
    # a_hat>=0 for all xi: 1+cosrow(xi).a >= 0
    for xi in V:
        r=np.zeros(N); r[:24]=cosrow(xi); rows.append(r); lb.append(-1); ub.append(np.inf)
    # sum rule a(0)=1: 2 sum a_j = M-1
    r=np.zeros(N); r[:24]=2.0; rows.append(r); lb.append(M-1); ub.append(M-1)
    # T_i = M*(3 + sum_r cosrow(r xi).a) -- careful: cosrow defined 2cos over Dreps; a_hat=1+cosrow@a
    for i,xi in enumerate(reps):
        r=np.zeros(N); r[:24]=-M*sum(cosrow(tuple((k*t)%7 for t in xi)) for k in (1,2,4)); r[24+i]=1
        rows.append(r); lb.append(3*M); ub.append(3*M)
    for i in range(8):
        r=np.zeros(N); r[24+i]=-2; r[32+i]=7
        rows.append(r); lb.append(M*M); ub.append(M*M)
    if force_positive:
        for xi in V:
            if xi==(0,0): continue
            r=np.zeros(N); r[:24]=cosrow(xi); rows.append(r); lb.append(-1+pint/M); ub.append(np.inf)
    A=np.array(rows)
    integ=np.zeros(N); integ[24:]=1
    lbv=np.r_[np.zeros(24), np.zeros(8), np.zeros(8)]
    ubv=np.r_[np.ones(24), np.full(8,M*M), np.full(8,M*M)]
    for j in Dr: ubv[j]=0
    res=milp(c=np.zeros(N), constraints=LinearConstraint(A,np.array(lb),np.array(ub)), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":600})
    print("M",M,"pos",force_positive,"status",res.status,str(res.message)[:60])
    if res.x is None: return None
    a=res.x[:24]; T=res.x[24:32]; Q=res.x[32:]
    print(" T",[int(round(t)) for t in T]); print(" Q",[int(round(q)) for q in Q])
    e1=2*math.cos(2*math.pi/7); e2v=2*math.cos(4*math.pi/7)
    for i,xi in enumerate(reps):
        vals=[M*(1+cosrow(tuple((k*t)%7 for t in xi))@a) for k in (1,2,4)]
        e2=vals[0]*vals[1]+vals[1]*vals[2]+vals[2]*vals[0]; e3=vals[0]*vals[1]*vals[2]
        print("  %s vals %s T=%s e2=%.4f e3=%.4f"%(xi,np.round(vals,4),round(sum(vals),4),e2,e3))
    return a,T,Q

if __name__=="__main__":
    solve(11,True)
    solve(11,False)

