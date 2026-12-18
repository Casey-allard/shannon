import numpy as np, cvxpy as cp, json, time, warnings
def build_adj(n):
    N=7**n
    digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; E=list(map(tuple,np.argwhere(np.triu(A,1))))
w=np.exp(2j*np.pi/7); TH2=11.006915699018135
reps=[(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
def phi(lab):
    a,b=lab; return np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
def solve_diag(lab, delta, phase):
    ph=phi(lab); v=np.real(np.exp(-1j*phase)*ph)
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(cp.multiply(v,cp.diag(X)))>=delta]
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return p, X

out={}
for lab in reps:
    p,X=solve_diag(lab,0.7115,0.0)
    out[str(lab)]=None if p.value is None else float(p.value)
    print('orbit',lab,'diag-bias .7115 val',out[str(lab)],p.status, flush=True)
    with open('bc_diag_allorbits_07115.json','w') as f: json.dump(out,f,indent=1)

# inspect optimal X for (1,3)
p,X=solve_diag((1,3),0.7115,0.0)
Xv=X.value; ev=np.linalg.eigvalsh(Xv); dg=np.diag(Xv)
print('rank>1e-6',(ev>1e-6).sum(),'eig top',np.round(ev[-10:],4))
a,b=(1,3); vals=np.array([(a*(i//7)+b*(i%7))%7 for i in range(49)])
for c in range(7): print('slice',c,'sum diag %.4f'%dg[vals==c].sum(), 'n/10', 'unnorm %.6f'%(dg[vals==c].sum()*10))
print('diag',np.round(dg,4))
print('value',p.value)
np.save('X_diag_07115.npy',Xv)