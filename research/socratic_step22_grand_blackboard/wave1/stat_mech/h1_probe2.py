import os, json, time
os.environ.setdefault('OMP_NUM_THREADS','8')
import numpy as np
from scipy.optimize import minimize
import cvxpy as cp

def cycle_W(q, alpha):
    W = np.eye(q)*1.0
    for x in range(q):
        W[x,(x+1)%q] += alpha; W[x,(x-1)%q] += alpha
    return W

def dft_unitary(q):
    x = np.arange(q)[:,None]; xi = np.arange(q)[None,:]
    return np.exp(2j*np.pi*x*xi/q)/np.sqrt(q)

def build_KL(q, alpha, n):
    lam = np.array([1 + 2*alpha*np.cos(2*np.pi*k/q) for k in range(q)])
    negmodes = set(np.where(lam < -1e-14)[0].tolist())
    if n == 1:
        lams = lam; w3 = np.array([1 if k in negmodes else 0 for k in range(q)])
    else:
        lams = np.kron(lam, lam)
        w3 = np.array([(i in negmodes)+(j in negmodes) for i in range(q) for j in range(q)])
    U = dft_unitary(q); Ufull = U if n==1 else np.kron(U,U)
    lp = np.where(w3%2==0, np.maximum(lams,0), 0.0)
    lm = np.where(w3%2==1, np.maximum(-lams,0), 0.0)
    Kp = np.real((Ufull*lp[None,:]) @ Ufull.conj().T)
    Km = np.real((Ufull*lm[None,:]) @ Ufull.conj().T)
    return Kp, Km

def E_qp(q, alpha, n):
    # simplex QP solved by SLSQP on softmax-free formulation? use cvxpy CLARABEL on scaled matrix
    W = cycle_W(q, alpha); L = np.kron(W,W) if n==2 else W
    m = q**n
    p = cp.Variable(m, nonneg=True)
    prob = cp.Problem(cp.Minimize(cp.quad_form(p, cp.psd_wrap(L))), [cp.sum(p)==1])
    try:
        prob.solve(solver='CLARABEL', tol_gap_abs=1e-11, tol_feas=1e-11)
        return float(prob.value), p.value.copy()
    except Exception:
        return np.nan, None

def D_of(Kp):
    m = Kp.shape[0]
    fun = lambda s: -(s.sum() - 0.5*s@(Kp@s)); jac = lambda s: -(1.0 - Kp@s)
    best = -1e9; bests=None
    starts = [np.full(m,0.5), np.full(m,0.2), np.zeros(m)]
    rng = np.random.default_rng(7)
    for _ in range(8): starts.append(rng.random(m))
    for s0 in starts:
        r = minimize(fun, s0, jac=jac, method='L-BFGS-B', bounds=[(0,1)]*m, options={'ftol':1e-15,'gtol':1e-13,'maxiter':4000})
        if -r.fun > best: best=-r.fun; bests=r.x.copy()
    return best, bests

if __name__ == '__main__':
    u1 = 1/(2*np.cos(np.pi/7)); th7 = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
    print('u1',u1,'theta',th7)
    print('=== C7 ===')
    for a in [u1, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0]:
        for n in [1,2]:
            Kp,Km = build_KL(7,a,n)
            e,_ = E_qp(7,a,n)
            D,_ = D_of(Kp)
            print(f'C7 alpha={a:.6f} n={n}: E={e:.8f} 1/E={1/e:.6f} D={D:.8f} 2D={2*D:.6f} gap_rate={np.log(1/e)/n - 2*D/n:.6f}')
    print('=== C5 gate ===')
    for a in [0.5, 0.6180339887, 0.8, 1.0]:
        for n in [1,2]:
            Kp,Km = build_KL(5,a,n)
            e,_ = E_qp(5,a,n)
            D,_ = D_of(Kp)
            print(f'C5 alpha={a:.6f} n={n}: E={e:.8f} 1/E={1/e:.6f} D={D:.8f} 2D={2*D:.6f} gap_rate={np.log(1/e)/n - 2*D/n:.6f}')
