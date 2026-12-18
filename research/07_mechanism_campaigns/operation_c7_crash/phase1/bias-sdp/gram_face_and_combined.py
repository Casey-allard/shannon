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
def Qmat(lab):
    p=phi(lab); return np.outer(p.conj(),p).real
def solve(p):
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return p.status, (None if p.value is None else float(p.value))

# 1) gram max over theta-optimal face, all reps
gm={}
for lab in reps:
    Q=Qmat(lab); X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(X)>=TH2-1e-7]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(Q,X))),cons)
    st,val=solve(p); gm[str(lab)]=val/TH2 if val is not None else None
    print('gram face max',lab, gm[str(lab)], st, flush=True)
    with open('gram_face_max.json','w') as f: json.dump(gm,f,indent=1)

# 2) combined bias at delta=.7115 phase 0: diag bias>=d and gram bias>=d^2
d=0.7115; lab=(1,3); v=np.real(phi(lab)); Q=Qmat(lab)
X=cp.Variable((N,N),symmetric=True)
cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]
cons += [cp.sum(cp.multiply(v,cp.diag(X)))>=d, cp.sum(cp.multiply(Q,X))>=d*d*cp.sum(X)]
p=cp.Problem(cp.Maximize(cp.sum(X)),cons); st,val=solve(p)
print('combined diag+gram at .7115:',val,st)
if X.value is not None:
    print('  achieved sumX',np.sum(X.value),'diagbias',v@np.diag(X.value),'grambias',np.sum(Q*X.value)/np.sum(X.value))
with open('bc_combined_07115.json','w') as f: json.dump(dict(val=val,status=st),f,indent=1)

# 3) what is the Gram bias of the diag-only-constrained optimum?
X2=cp.Variable((N,N),symmetric=True)
cons=[X2>>0, cp.trace(X2)==1]+[X2[i,j]==0 for i,j in E]+[cp.sum(cp.multiply(v,cp.diag(X2)))>=d]
p2=cp.Problem(cp.Maximize(cp.sum(X2)),cons); st2,val2=solve(p2)
print('diag-only val',val2,'gram bias at its opt',np.sum(Q*X2.value)/np.sum(X2.value))