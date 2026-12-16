"""Round 3 mixed LM library: fast apply_mixed (banded circulant), FW, active-set KKT."""
import numpy as np, math, json

U1 = 1.0/(2.0*math.cos(math.pi/7.0))
U1_5 = 1.0/(2.0*math.cos(math.pi/5.0))
TH = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def apply_mixed(X, d, k, beta=1.0, q=7, u1=None):
    """X is an array of shape (q,)*d; apply M_{d,k}(beta)=L^\otimes(d-k) \otimes (I+beta A)^\otimes k.
    L = I + u1 A, Q = I + beta A. Works in place via rolls."""
    if u1 is None:
        u1 = U1 if q == 7 else U1_5
    Y = X.copy()
    for ax in range(d):
        off = u1 if ax < d-k else beta
        Y = Y + off * (np.roll(Y, 1, axis=ax) + np.roll(Y, -1, axis=ax))
    return Y

def energy(p, d, k, beta=1.0, q=7, u1=None):
    X=p.reshape((q,)*d)
    return float(np.sum(p * apply_mixed(X, d, k, beta, q, u1).reshape(-1)))

def energy_grad(p, d, k, beta=1.0, q=7, u1=None):
    """return E, g = M p (so grad of p^T M p is 2g)."""
    X=p.reshape((q,)*d)
    g=apply_mixed(X, d, k, beta, q, u1).reshape(-1)
    return float(p@g), g

def fw(p, d, k, beta=1.0, q=7, iters=5000, tol=1e-15, u1=None):
    """Frank-Wolfe with exact line search (min over simplex of p^T M p)."""
    p=np.asarray(p,float).copy(); p/=p.sum()
    for it in range(iters):
        E,g=energy_grad(p,d,k,beta,q,u1)
        j=int(np.argmin(g)); gmin=g[j]
        if E-gmin <= tol*max(1.0,abs(E)): break
        den=1.0-2.0*gmin+E   # d^T M d for d=e_j-p : M_jj + E - 2 g_j, M_jj=1
        t=(E-gmin)/den if den>0 else 1.0
        t=min(1.0,max(0.0,t))
        p *= (1.0-t); p[j]+=t
    return p

def kkt_from_support(S, d, k, beta=1.0, q=7, u1=None):
    """Solve M_SS x = lam 1 on support S; return p (full), lam or None."""
    S=np.asarray(S,dtype=int)
    if u1 is None: u1=U1 if q==7 else U1_5
    if len(S)==0: return None
    # build M_SS as dense matrix by applying M to basis (cost |S|* ...); use direct formula
    # use direct entries: M is tensor product of circulant band matrices; entry(x,y)=prod over axes
    # faster: materialize columns M e_y for y in S via apply_mixed on sparse X.
    # For |S| up to ~400 and d=6 this is expensive; instead compute entries by formula.
    coords=np.unravel_index(S, (q,)*d)
    # direct entry: multiply per-axis values: for L axes: diag if equal, u1 if |diff|=1, else 0
    # vectorized: for each axis compute diff==0 -> 1 (or for Q axes: diag 1), diff in +-1 -> off.
    C=np.stack(coords,1)  # (m,d)
    M=np.ones((len(S),len(S)))
    for ax in range(d):
        diff=(C[:,ax][:,None]-C[:,ax][None,:])%q
        diff=np.minimum(diff,q-diff)
        off=u1 if ax<d-k else beta
        M*=np.where(diff==0,1.0,np.where(diff==1,off,0.0))
    try:
        v=np.linalg.solve(M,np.ones(len(S)))
    except np.linalg.LinAlgError:
        return None
    if v.sum()<=0: return None
    x=v/v.sum()
    if x.min()< -1e-10: return None
    lam=1.0/x.sum()
    p=np.zeros(q**d); p[S]=x
    return p, lam, M

def refine(p, d, k, beta=1.0, q=7, rounds=3, u1=None):
    """FW + active-set KKT iteration. Returns (p, E, ok)."""
    p=fw(p,d,k,beta,q,iters=4000,u1=u1)
    for _ in range(rounds):
        S=np.where(p>1e-11)[0]
        r=kkt_from_support(S,d,k,beta,q,u1)
        if r is None: break
        p2,lam,M=r
        # check KKT: g_i >= lam for all i outside support? (min over p)
        E,g=energy_grad(p2,d,k,beta,q,u1)
        # local stationarity on face: g[S] should equal lam; outside >= lam
        if g.min() >= lam - 1e-8:
            return p2, E, True
        p=p2
    E=energy(p,d,k,beta,q,u1)
    return p,E,False
