import numpy as np, cvxpy as cp, json, time, warnings
def build_adj(n):
    N=7**n; digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; E=list(map(tuple,np.argwhere(np.triu(A,1))))
w=np.exp(2j*np.pi/7); TH2=11.006915699018135
def phi(lab):
    a,b=lab; return np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
def solve(p):
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return p.status, (None if p.value is None else float(p.value))
out={}
for lab in [(3,3),(2,3)]:
    best=-1; rows=[]
    for c in np.linspace(0,np.pi/7,9):
        v=np.real(np.exp(-1j*c)*phi(lab)); X=cp.Variable((N,N),symmetric=True)
        cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(cp.multiply(v,cp.diag(X)))>=0.7115]
        p=cp.Problem(cp.Maximize(cp.sum(X)),cons); st,val=solve(p)
        rows.append((float(c),val,st)); best=max(best,val if val is not None else -1)
    out[str(lab)]=dict(best=best,rows=rows)
    print('orbit',lab,'max over phase %.6f'%best, flush=True)
    print([(round(r[0],3),round(r[1],4)) for r in rows])
    with open('bc_diag_phase_otherorbits_07115.json','w') as f: json.dump(out,f,indent=1)