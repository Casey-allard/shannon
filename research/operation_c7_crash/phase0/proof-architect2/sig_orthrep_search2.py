import numpy as np
from scipy.optimize import least_squares

n=7
adj=np.zeros((n,n),dtype=int)
for i in range(n):
    adj[i,(i+1)%n]=1; adj[i,(i-1)%n]=1
nonedge=[(i,j) for i in range(n) for j in range(i+1,n) if adj[i,j]==0]
theta=3.3176672073940954

def u_of(x, dim):
    # dim 3 angles (a,b) ; dim 2 angle a
    if dim==2:
        return np.stack([np.cos(x[:n]), np.sin(x[:n])],1)
    a=x[:n]; b=x[n:2*n]
    return np.stack([np.sin(a)*np.cos(b), np.sin(a)*np.sin(b), np.cos(a)],1)

def run(dim, tvals, sign_pattern, mode):
    # S = diag(signs * tvals)
    best=(1e9,None)
    rng=np.random.default_rng(12345)
    for t in tvals:
        for trial in range(300):
            x0=rng.uniform(0,2*np.pi, (2 if dim==3 else 1)*n)
            if mode=="var":
                x0=np.concatenate([x0,[np.log(max(t,1e-3))]])
            def resfun(x):
                tt=np.exp(x[-1]) if mode=="var" else t
                u=u_of(x[:-1] if mode=="var" else x, dim)
                if dim==2: S=np.diag([1.0,-tt])
                elif sign_pattern=="21": S=np.diag([1.0,1.0,-tt])
                elif sign_pattern=="12": S=np.diag([1.0,-1.0,-1.0])
                elif sign_pattern=="20": S=np.diag([1.0,1.0,0.0])
                elif sign_pattern=="10": S=np.diag([1.0,0.0,0.0])
                M=u@S@u.T
                r=np.concatenate([[M[i,j] for i,j in nonedge],[M[i,i]-1.0 for i in range(n)]])
                return r
            try:
                sol=least_squares(resfun,x0,max_nfev=2000,gtol=1e-14,ftol=1e-14,xtol=1e-14)
            except Exception:
                continue
            rr=np.max(np.abs(sol.fun))
            if rr<best[0]: best=(rr,sol.x)
    return best

rng=np.random.default_rng(1)
print("=== sig 21, t fixed 0.5 ===", run(3,[0.5],"21","fix")[0])
print("=== sig 21, t var ===", run(3,[1.0],"21","var")[0])
print("=== sig 12 ===", run(3,[1.0],"12","fix")[0])
print("=== sig 11 (2D) t=1 ===", run(2,[1.0],"11","fix")[0])
print("=== sig 20 (PSD rank2) ===", run(3,[1.0],"20","fix")[0])
print("=== sig 10 (PSD rank1) ===", run(3,[1.0],"10","fix")[0])
