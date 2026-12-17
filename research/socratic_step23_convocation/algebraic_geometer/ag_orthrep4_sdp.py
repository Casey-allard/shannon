import numpy as np, itertools, warnings
warnings.filterwarnings('ignore')
import cvxpy as cp
from scipy.optimize import minimize

n=7; d=4
nonadj=[(i,j) for i in range(n) for j in range(i+1,n) if (j-i)%n not in (1,n-1)]
def cost(x):
    U=x.reshape(n,d); U=U/np.linalg.norm(U,axis=1,keepdims=True)
    return float(sum((U[i]@U[j])**2 for i,j in nonadj))
def grad(x):
    U=x.reshape(n,d); nr=np.linalg.norm(U,axis=1,keepdims=True); V=U/nr
    G=np.zeros_like(V)
    for i,j in nonadj:
        p=V[i]@V[j]; G[i]+=p*V[j]; G[j]+=p*V[i]
    G=(G-(G*V).sum(1,keepdims=True)*V)/nr
    return G.ravel()
rng=np.random.default_rng(7)
best=1e9; bx=None
for t in range(300):
    x=rng.normal(size=n*d)
    r=minimize(cost,x,jac=grad,method='L-BFGS-B',options=dict(maxiter=2000,ftol=1e-18,gtol=1e-14))
    if r.fun<best: best=r.fun; bx=r.x.copy()
U=bx.reshape(n,d); U=U/np.linalg.norm(U,axis=1,keepdims=True)
res=max(abs(U[i]@U[j]) for i,j in nonadj)
print('rep residual',best,res)
np.save('orthrep4_U.npy', U)

def sdp_bound(U):
    # min ||S||_1 s.t. u_i^T S u_j=0 nonadj, |u_i^T S u_i| >= 1
    m=U.shape[0]; d=U.shape[1]
    S=cp.Variable((d,d), symmetric=True)
    P=cp.Variable((d,d), symmetric=True); N=cp.Variable((d,d), symmetric=True)
    cons=[P>>0, N>>0, S==P-N]
    for i,j in nonadj: cons.append(U[i]@S@U[j]==0)
    # sign choice: relax |.| by requiring s_i u_i^T S u_i >= 1 for chosen signs; try all signs
    return S,P,N,cons

# try all 128 sign patterns, maximize t with ||S||_1<=1
bestval=1e9; bsign=None
for sg in itertools.product([1,-1], repeat=n):
    S=cp.Variable((d,d), symmetric=True); P=cp.Variable((d,d), symmetric=True); N=cp.Variable((d,d), symmetric=True)
    cons=[P>>0,N>>0,S==P-N, cp.trace(P)+cp.trace(N)<=1]
    for i,j in nonadj: cons.append(U[i]@S@U[j]==0)
    for i in range(n): cons.append(sg[i]*(U[i]@S@U[i])>=1)
    p=cp.Problem(cp.Minimize(0),cons)
    try: p.solve(solver='CLARABEL')
    except Exception: continue
    if p.status in ('optimal','optimal_inaccurate') and p.value is not None:
        # objective is feasibility; check feasible -> ratio <=1 (we normalized ||S||_1<=1 and |diag|>=1)
        bestval=1.0; bsign=sg; break
print('sign pattern feasible?', bestval, bsign)
