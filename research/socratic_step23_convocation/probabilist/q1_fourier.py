
import numpy as np, itertools, json, sys
from scipy.optimize import minimize

def build(n):
    # frequencies in {0,1,-1}^n  (represent -1 as 6)
    cube = list(itertools.product([0,1,6], repeat=n))
    reps=[]; repidx={}
    for xi in cube:
        if all(t==0 for t in xi): continue
        neg = tuple((-t)%7 for t in xi)
        if xi < neg:  # lexicographic representative
            reps.append(xi); repidx[xi]=len(reps)-1
        elif xi==neg:
            pass
    # for xi == -xi (only possible xi=0 mod7 for odd 7 -> only zero; none)
    R=len(reps)
    # build coordinate matrix for h(x): cos and sin for each rep.
    # x grid: all x in Z7^n
    X = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int32)  # (7^n, n)
    C=np.zeros((len(X),R)); S=np.zeros((len(X),R))
    for r,xi in enumerate(reps):
        theta = 2*np.pi*(X @ np.array(xi)) / 7.0
        C[:,r]=np.cos(theta); S[:,r]=np.sin(theta)
    # objective indices: for j in range(n): vector e_j; find rep (e_j or -e_j)
    objidx=[]
    for j in range(n):
        e=np.zeros(n,dtype=int); e[j]=1
        ep=tuple(e); en=tuple((-e)%7)
        if ep in repidx: objidx.append(repidx[ep])
        else: objidx.append(repidx[en])
    return dict(cube=cube,reps=reps,R=R,X=X,C=C,S=S,objidx=objidx)

# check: H(xi)=u+iv for rep xi. objective Q1 = 2*sum_j |H(e_j)|^2.
def objective(z,n,b):
    u=z[:b['R']]; v=z[b['R']:]
    return -2.0*np.sum(u[b['objidx']]**2+v[b['objidx']]**2)/n

def neg_h(z,n,b):
    # h*7^n = 1 + 2(C u - S v)
    u=z[:b['R']]; v=z[b['R']:]
    return 1.0+2*(b['C']@u - b['S']@v)

def run(n, nstart=30, seed=0):
    b=build(n); R=b['R']; rng=np.random.default_rng(seed)
    best=(-1,None)
    for t in range(nstart):
        z0=rng.normal(size=2*R)*0.05
        if t==0: z0[:]=0
        # penalty method: minimize -Q + mu * sum(max(0,-h)^2), mu increasing
        z=z0.copy()
        mu=10.0
        for it in range(8):
            def f(z):
                q=-(2.0*np.sum(z[:R][b['objidx']]**2+z[R:][b['objidx']]**2))/n
                nh=neg_h(z,n,b)
                return q + mu*np.sum(np.minimum(nh,0)**2)
            res=minimize(f,z,method='L-BFGS-B',options=dict(maxiter=2000,ftol=1e-16,gtol=1e-12))
            z=res.x; mu*=10
        nh=neg_h(z,n,b)
        Q=2*np.sum(z[:R][b['objidx']]**2+z[R:][b['objidx']]**2)
        ok = nh.min()>-1e-7
        if ok and Q>best[0]: best=(Q,z.copy())
        if ok: print(f"n={n} start {t}: Q1={Q:.6f} q={Q/n:.6f} Lam={0.52604754-0.4739525*Q/n:.6f} minh={nh.min():.2e}", flush=True)
    print("BEST", n, best[0], best[0]/n, 0.52604754-0.4739525*best[0]/n)
    return best

if __name__=="__main__":
    for n in [1,2]:
        best=run(n,nstart=40,seed=1)
        np.save(f"q1_best_n{n}.npy",best[1])
