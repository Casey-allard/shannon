import itertools, math, numpy as np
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

def solve(M, eps=None, tlim=120):
    # vars a(24), T(8), Q(8); optional positivity ahat>=eps
    N=24+16; rows=[]; lb=[]; ub=[]
    for xi in V:
        r=np.zeros(N); r[:24]=cosrow(xi); rows.append(r); lb.append(-1 if eps is None else -1+eps/M); ub.append(np.inf)
    r=np.zeros(N); r[:24]=2.0; rows.append(r); lb.append(M-1); ub.append(M-1)
    for i,xi in enumerate(reps):
        r=np.zeros(N); r[:24]=-M*sum(cosrow(tuple((k*t)%7 for t in xi)) for k in (1,2,4)); r[24+i]=1
        rows.append(r); lb.append(3*M); ub.append(3*M)
    for i in range(8):
        r=np.zeros(N); r[24+i]=-2; r[32+i]=7
        rows.append(r); lb.append(M*M); ub.append(M*M)
    A=np.array(rows); integ=np.zeros(N); integ[24:]=1
    lbv=np.r_[np.zeros(24), np.zeros(8), np.zeros(8)]; ubv=np.r_[np.ones(24), np.full(8,M*M), np.full(8,M*M)]
    for j in Dr: ubv[j]=0
    res=milp(np.zeros(N), constraints=LinearConstraint(A,np.array(lb),np.array(ub)), integrality=integ, bounds=Bounds(lbv,ubv), options={"time_limit":tlim})
    return res

if __name__=="__main__":
    epslist=[None,1e-8,1e-5,1e-3,1e-2,0.005,0.01,0.02,0.1,1.0]
    for eps in epslist:
        res=solve(11,eps,120)
        print("eps",eps,"->",res.status,str(res.message)[:60],flush=True)
