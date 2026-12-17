import numpy as np, cvxpy as cp, json, time, itertools
np.set_printoptions(precision=5, suppress=True)

def build_adj(n):
    N=7**n
    digs=np.array([[ (i//(7**k))%7 for k in range(n)] for i in range(N)])
    D=(digs[:,None,:]-digs[None,:,:])%7
    ok=((D==0)|(D==1)|(D==6)).all(axis=2)
    A=ok & ~np.eye(N,dtype=bool)
    return A

n=2; A2=build_adj(n); A1=build_adj(1)
edges2=np.argwhere(np.triu(A2,1)); E2=list(map(tuple,edges2))

def solve_theta(A, solver='CLARABEL'):
    N=A.shape[0]; edges=np.argwhere(np.triu(A,1))
    X=cp.Variable((N,N),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[i,j]==0 for i,j in edges]
    p=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    p.solve(solver=solver,tol_gap_abs=1e-11,tol_gap_rel=1e-11,tol_feas=1e-11,max_iter=700)
    return p.value, X.value

th1,X1=solve_theta(A1); print('theta1 %.12f'%th1)
th2,X2=solve_theta(A2); print('theta2 %.12f'%th2, 'theta1^2 %.12f'%(th1**2))

# basis characters
w=np.exp(2j*np.pi/7)
labs=[(a,b) for a in range(7) for b in range(7)]
F=np.array([[w**((a*(i//7)+b*(i%7))%7) for i in range(49)] for a,b in labs])
F1=np.array([[w**((a*i)%7) for i in range(7)] for a in range(7)])

def bias(p):
    z=F@p; return np.abs(z[1:]).max()/p.sum()
def bias1(p):
    z=F1@p; return np.abs(z[1:]).max()/p.sum()

p1=np.diag(X1); print('X1 diag',p1, 'bias1 %.6f'%bias1(p1),'rank',(np.linalg.eigvalsh(X1)>1e-8).sum())
Xtt=np.kron(X1,X1)  # careful ordering: kron(A,B)[i*7+j,k*7+l]=A_ik B_jl -> matches i//7,i%7 indexing
print('Xtensor maxdiff adj constraint', np.abs(Xtt[np.array([e[0] for e in E2]),np.array([e[1] for e in E2])]).max())
print('Xtensor val %.12f'%np.sum(Xtt), 'tr %.6f'%np.trace(Xtt), 'mineig %.3e'%np.linalg.eigvalsh(Xtt).min())
p_tt=np.diag(Xtt); print('tensor diag bias %.6f'%bias(p_tt), 'bias1 %.6f'%bias1(p1))
p_th=np.diag(X2); print('solver opt diag bias %.6f'%bias(p_th), 'diag range',p_th.min(),p_th.max(), 'rank',(np.linalg.eigvalsh(X2)>1e-7).sum())

# Gram bias of optima: Q_ell(X)=psi^H X psi / <J,X>
def gram_bias(X):
    out={}
    for rep in [(1,3),(0,1),(1,1),(1,2),(2,2),(2,3),(3,3),(0,2),(0,3)]:
        a,b=rep
        psi=np.array([w**((a*(i//7)+b*(i%7))%7) for i in range(49)])
        q=np.vdot(psi, X@psi).real/np.sum(X)
        out[rep]=float(q)
    return out
print('gram bias tensor', gram_bias(Xtt))
print('gram bias solver', gram_bias(X2))

# also n=1 diag bias of tensor: equals bias1(p1)^2?
print('bias tensor^2', bias1(p1)**2)

# save
np.save('X1.npy',X1); np.save('X2.npy',X2); np.save('Xtt.npy',Xtt)
with open('face_bias_probe.json','w') as f:
    json.dump(dict(theta1=float(th1),theta2=float(th2),bias1=float(bias1(p1)),bias_tensor=float(bias(p_tt)),bias_solver=float(bias(p_th))),f,indent=1)
print('done')