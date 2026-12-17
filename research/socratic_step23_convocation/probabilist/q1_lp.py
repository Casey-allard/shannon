
import numpy as np, itertools
from scipy.optimize import linprog

def build(n):
    cube=list(itertools.product([0,1,6],repeat=n))
    reps=[]
    for xi in cube:
        if all(t==0 for t in xi): continue
        neg=tuple((-t)%7 for t in xi)
        if xi<neg: reps.append(xi)
    R=len(reps)
    X=np.array(list(itertools.product(range(7),repeat=n)),dtype=np.int32)
    C=np.zeros((len(X),R)); S=np.zeros((len(X),R))
    for r,xi in enumerate(reps):
        th=2*np.pi*(X@np.array(xi))/7.0
        C[:,r]=np.cos(th); S[:,r]=np.sin(th)
    # A z >= -1 with z=(u,v): 2(C u - S v) >= -1
    A=np.hstack([2*C, -2*S])
    # level-1 indices in z: for each j, find rep = e_j or -e_j; sign matters
    idx=[]; sgn=[]
    for j in range(n):
        e=np.zeros(n,dtype=int); e[j]=1
        ep=tuple(e); en=tuple((-e)%7)
        if ep in reps: idx.append(reps.index(ep)); sgn.append(1)
        else: idx.append(reps.index(en)); sgn.append(-1)
    # objective linear: u.weight on u_j and v_j. Note if rep is -e_j then H(e_j)=conj(H(rep))...
    return dict(n=n,R=R,reps=reps,X=X,C=C,S=S,A=A,idx=idx,sgn=sgn)

def lin_opt(b, direction):
    # direction is 2n vector over (u_j,v_j) j=0..n-1
    n=b['n']; R=b['R']
    c=np.zeros(2*R)
    for j in range(n):
        k=b['idx'][j]
        c[k] += direction[2*j]      # u
        c[R+k] += direction[2*j+1]  # v
    res=linprog(-c, A_ub=-b['A'], b_ub=np.ones(b['A'].shape[0]), bounds=[(None,None)]*2*R, method='highs')
    return res

def w_of(b,z):
    n=b['n']; R=b['R']
    w=np.zeros(2*n)
    for j in range(n):
        k=b['idx'][j]
        w[2*j]=z[k]*b['sgn'][j]; w[2*j+1]=z[R+k]*b['sgn'][j]
    return w

def search(n,ntry=300,seed=0):
    b=build(n); rng=np.random.default_rng(seed)
    wbest=np.zeros(2*n); qbest=0
    seen={}
    for t in range(ntry):
        d=rng.normal(size=2*n)
        res=lin_opt(b,d)
        if not res.success: print('fail',res.message); continue
        w=w_of(b,res.x); q=2*np.sum(w**2)/n
        key=tuple(np.round(w,5))
        if q>qbest:
            qbest=q; wbest=w.copy(); zbest=res.x.copy()
            print(f"n={n} t={t}: q={q:.6f} Lam={0.52604754-0.4739525*q:.6f}")
    # local improvement: for best w try directions w +- random perturbations via LP
    for it in range(2000):
        d=wbest+rng.normal(size=2*n)*rng.choice([0.05,0.2,0.5,1.0])
        res=lin_opt(b,d); w=w_of(b,res.x); q=2*np.sum(w**2)/n
        if q>qbest+1e-10:
            qbest=q; wbest=w.copy(); zbest=res.x.copy()
            print(f"n={n} loc it {it}: q={q:.6f} Lam={0.52604754-0.4739525*q:.6f}")
    print("BEST",n,qbest, 0.52604754-0.4739525*qbest)
    np.save(f"q1_lp_best_n{n}.npy", zbest)
    return qbest

if __name__=="__main__":
    search(2, ntry=200, seed=3)
