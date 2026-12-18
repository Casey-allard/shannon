import os, json, time
os.environ.setdefault('OMP_NUM_THREADS','8')
import numpy as np
from scipy.optimize import minimize
import cvxpy as cp

np.set_printoptions(precision=10, suppress=True)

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
    W = cycle_W(q, alpha); L = np.kron(W,W) if n==2 else W
    m = q**n
    p = cp.Variable(m, nonneg=True)
    prob = cp.Problem(cp.Minimize(cp.quad_form(p, cp.psd_wrap(L))), [cp.sum(p)==1])
    for solv in ['CLARABEL','OSQP','SCS']:
        try:
            prob.solve(solver=solv)
            if prob.status in ('optimal','optimal_inaccurate'):
                return float(prob.value), p.value.copy(), prob.status
        except Exception as e:
            pass
    return np.nan, None, 'fail'

def psi_inf(c, Kp):
    # max_{0<=s<=1} c^T s - .5 s^T Kp s
    m = len(c)
    fun = lambda s: -(c@s - 0.5*s@(Kp@s))
    jac = lambda s: -(c - Kp@s)
    res = minimize(fun, np.full(m, 0.5), jac=jac, method='L-BFGS-B', bounds=[(0,1)]*m,
                   options={'ftol':1e-14,'gtol':1e-12,'maxiter':2000,'maxfun':10000})
    s = res.x
    return c@s - 0.5*s@(Kp@s), s, res

if __name__ == '__main__':
    rng = np.random.default_rng(12345)
    q,n,alpha = 7,2,1.0
    Kp,Km = build_KL(q,alpha,n)
    w,v = np.linalg.eigh(Km); w=np.maximum(w,0); r=np.sum(w>1e-12)
    B = v[:, w>1e-12]*np.sqrt(w[w>1e-12])[None,:]
    print('rank Km', r, 'Km trace', np.trace(Km), 'Kp trace', np.trace(Kp))
    # E2(1) exact = 0.1
    e,_,st = E_qp(q,alpha,n); print('E2(1)=',e,'status',st)
    # timing for one QP
    g = B@rng.standard_normal(r)
    c = 1.0 + g
    t0=time.time(); val,s,res = psi_inf(c,Kp); t1=time.time()
    print('psi_inf',val,'time',t1-t0,'success',res.success,'nit',res.nit)
    # compare cvxpy solve for same g
    ss = cp.Variable(q**n)
    pr = cp.Problem(cp.Maximize(c@ss - 0.5*cp.quad_form(ss, cp.psd_wrap(Kp))), [ss>=0, ss<=1])
    pr.solve(solver='CLARABEL'); print('cvxpy val', pr.value, 'diff', pr.value-val)
    # Monte Carlo
    M = 200
    vals=[]
    t0=time.time()
    for i in range(M):
        g = B@rng.standard_normal(r); c = 1.0+g
        v1,_,_ = psi_inf(c,Kp); vals.append(v1)
    vals=np.array(vals); t1=time.time()
    print('M',M,'mean',vals.mean(),'se',vals.std(ddof=1)/np.sqrt(M),'time',t1-t0)
    print('annealed exponent 1/E2=',1/e,' quenched 2*Epsi=',2*vals.mean())
    print('gap per coord = (1/(2n))(1/E2 - 2 Epsi) =', 0.25*(1/e - 2*vals.mean()))
    print('A=log(1/E2)/n', np.log(1/e)/n, 'Q=2Epsi/n', 2*vals.mean()/n, 'A-Q', np.log(1/e)/n-2*vals.mean()/n)
