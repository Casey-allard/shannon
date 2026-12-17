import numpy as np, cvxpy as cp, json, time
np.set_printoptions(precision=5, suppress=True)

def build_adj(n):
    N=7**n
    digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    return ok & ~np.eye(N,dtype=bool)
A=build_adj(2); N=49; edges=np.argwhere(np.triu(A,1)); E=list(map(tuple,edges))
w=np.exp(2j*np.pi/7)
theta=np.load('X2.npy') if False else None
TH2=11.006915699018135

def base_cons(X):
    return [X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in E]

def face_max_diag(lab, nphase=21, eps=1e-8):
    a,b=lab
    ph=np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
    best=-1; bestc=None; rows=[]
    for c in np.linspace(0,np.pi/7,nphase):
        v=np.real(np.exp(-1j*c)*ph)
        X=cp.Variable((N,N),symmetric=True)
        cons=base_cons(X)+[cp.sum(X)>=TH2-eps]
        p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(v,cp.diag(X)))),cons)
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
        rows.append((float(c),float(p.value),p.status))
        if p.value>best: best=p.value; bestc=c
    return best,bestc,rows

t=time.time()
best,bestc,rows=face_max_diag((1,3))
print('max diag bias over opt face (1,3): %.6f at phase %.4f time %.1f'%(best,bestc,time.time()-t))
print('top rows', sorted([r[1] for r in rows])[-5:])

# Gram max over optimal face for all 9 orbit reps
reps=[(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
gm={}
for rep in reps:
    a,b=rep
    psi=np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
    Q=np.outer(psi.conj(),psi).real  # Re(psi psi^*)
    X=cp.Variable((N,N),symmetric=True)
    cons=base_cons(X)+[cp.sum(X)>=TH2-1e-8]
    p=cp.Problem(cp.Maximize(cp.sum(cp.multiply(Q,X))),cons)
    p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    gm[rep]=float(p.value/TH2)
    print('gram max over face',rep,'%.6f'%gm[rep])
with open('face_max_bias.json','w') as f: json.dump(dict(diag13=best,phase=float(bestc),gram=gm),f,indent=1)