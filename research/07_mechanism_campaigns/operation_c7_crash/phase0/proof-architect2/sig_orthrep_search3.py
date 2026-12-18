import numpy as np
from scipy.optimize import least_squares

n=7
adj=np.zeros((n,n),dtype=int)
for i in range(n):
    adj[i,(i+1)%n]=1; adj[i,(i-1)%n]=1
nonedge=[(i,j) for i in range(n) for j in range(i+1,n) if adj[i,j]==0]
theta=3.3176672073940954

def u_of(x):
    a=x[:n]; b=x[n:2*n]
    return np.stack([np.sin(a)*np.cos(b), np.sin(a)*np.sin(b), np.cos(a)],1)

def run(signs, ntrials=250):
    # S = diag(signs * weights), weights positive; normalize trace=1 via softmax-ish
    # params: angles (2n) + logits for weights (3)
    best=1e9
    rng=np.random.default_rng(7)
    for tr in range(ntrials):
        x0=np.concatenate([rng.uniform(0,2*np.pi,2*n), rng.normal(0,0.5,3)])
        def resfun(x):
            w=np.exp(x[2*n:]); w=w/w.sum()
            S=np.diag(np.array(signs)*w*3.0)   # trace norm 3.0 (we want <theta; choose 3.0)
            u=u_of(x[:2*n]); M=u@S@u.T
            r=np.concatenate([[M[i,j] for i,j in nonedge],[M[i,i]-1.0 for i in range(n)]])
            return r
        try:
            sol=least_squares(resfun,x0,max_nfev=1200,gtol=1e-13,ftol=1e-13,xtol=1e-13)
        except Exception: continue
        rr=np.max(np.abs(sol.fun))
        if rr<best: best=rr
    return best

for name,sg in [("21",[1,1,-1]),("12",[1,-1,-1]),("11",[1,-1,0]),("30",[1,1,1])]:
    if name=="11":
        # 2D vectors: use angles 2n? just use 3D with z=0 via angles? use u=(cos a, sin a, 0) -> only need a
        pass
    print(name, run(sg, 200))
