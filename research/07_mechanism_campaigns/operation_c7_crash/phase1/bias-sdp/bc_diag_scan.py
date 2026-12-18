import numpy as np, cvxpy as cp, json, time, sys, os, warnings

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
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]
    cons.append(cp.sum(cp.multiply(v,cp.diag(X)))>=delta)
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    t=time.time()
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    out=dict(delta=float(delta),phase=float(phase),status=p.status,val=(None if p.value is None else float(p.value)),time=time.time()-t,nwarn=len(ww))
    return out

lab=(1,3)
phases=list(np.linspace(0,np.pi/7,15))
res=[]
for c in phases:
    r=solve_diag(lab,0.7115,float(c)); res.append(r)
    print('phase %.4f val %.5f %s t %.1f'%(c,r['val'] or -1,r['status'],r['time']), flush=True)
    with open('bc_diag_scan_07115.json','w') as f: json.dump(res,f,indent=1)
print('max',max([r['val'] for r in res if r['val'] is not None]))