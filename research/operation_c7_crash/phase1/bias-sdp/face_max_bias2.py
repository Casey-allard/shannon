import numpy as np, cvxpy as cp, json, time, warnings
np.set_printoptions(precision=5, suppress=True)
def build_adj(n):
    N=7**n
    digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; E=list(map(tuple,np.argwhere(np.triu(A,1))))
w=np.exp(2j*np.pi/7); TH2=11.006915699018135
def solve(p):
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return p.status, p.value, len(ww)
a,b=1,3; ph=np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
best=-1; rows=[]
for c in np.linspace(0,np.pi/7,21):
    v=np.real(np.exp(-1j*c)*ph)
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(X)>=TH2-1e-7]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(v,cp.diag(X)))),cons)
    st,val,nw=solve(p); rows.append((float(c),float(val),st,nw))
    best=max(best,val)
print('max diag bias over opt face: %.5f'%best)
print('phases', [(round(r[0],3),round(r[1],4)) for r in rows])
# symmetry check a few phases outside interval
for c in [np.pi/7+0.1, np.pi/2, 3.0]:
    v=np.real(np.exp(-1j*c)*ph); X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(X)>=TH2-1e-7]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(v,cp.diag(X)))),cons)
    st,val,nw=solve(p); print('phase',round(c,3),'val',round(val,4))

reps=[(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
gm={}
for rep in reps:
    a,b=rep; psi=np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
    Q=np.outer(psi.conj(),psi).real
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]+[cp.sum(X)>=TH2-1e-7]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(Q,X))),cons)
    st,val,nw=solve(p); gm[rep]=float(val/TH2); print('gram max face',rep,'%.5f'%gm[rep],st)
with open('face_max_bias.json','w') as f: json.dump(dict(diag13=float(best),rows=rows,gram=gm),f,indent=1)