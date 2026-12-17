import numpy as np, cvxpy as cp, json, time, warnings
def build_adj(n):
    N=7**n
    digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; E=list(map(tuple,np.argwhere(np.triu(A,1))))
w=np.exp(2j*np.pi/7); TH2=11.006915699018135
def phi(lab):
    a,b=lab; return np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])

def solve_diag(lab, delta, phase):
    ph=phi(lab); v=np.real(np.exp(-1j*phase)*ph)
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(cp.multiply(v,cp.diag(X)))>=delta]
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return (None if p.value is None else float(p.value)), p.status

deltas=[0.0,0.2,0.3,0.4,0.5,0.6,0.65,0.7,0.7115,0.7306,0.7406,0.755,0.7741,0.8,0.85,0.9,1.0]
res={}
for d in deltas:
    v,st=solve_diag((1,3),d,0.0); res[str(d)]=v
    print('delta %.4f val %.5f %s'%(d,v,st), flush=True)
    with open('bc_diag_curve_phase0.json','w') as f: json.dump(res,f,indent=1)
print('done')