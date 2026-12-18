import sys, numpy as np, time
sys.path.insert(0,'/home/callard/shannon/scripts')
from calibration_suite import build_g27
verts,A=build_g27(); A=np.asarray(A,float)

def fw(M,p0,iters=5000):
    p=np.maximum(p0.copy(),0); p/=p.sum()
    for it in range(iters):
        g=M@p; E=float(p@g); j=int(np.argmin(g))
        if E-g[j] < 1e-14*max(1.0,abs(E)): break
        den=E-2*g[j]+M[j,j]
        t=(E-g[j])/den if den>1e-18 else 1.0
        t=min(1.0,max(0.0,t))
        p=(1-t)*p; p[j]+=t
    return p

def kkt(M,p):
    S=np.where(p>1e-9)[0]
    if len(S)==0 or len(S)>200: return None
    Ms=M[np.ix_(S,S)]
    try: w=np.linalg.solve(Ms,np.ones(len(S)))
    except np.linalg.LinAlgError: return None
    if np.any(w<=0): return None
    w=w/w.sum(); q=np.zeros(M.shape[0]); q[S]=w
    E=float(q@(M@q)); return q,E

def minE(M,nstarts=60,seed=0):
    rng=np.random.default_rng(seed); N=M.shape[0]; best=1e9; bp=None
    inits=[np.ones(N)/N]
    for t in range(nstarts):
        if t%3==0: inits.append(rng.dirichlet(np.ones(N)*0.3))
        elif t%3==1: inits.append(rng.dirichlet(np.ones(N)*1.0))
        else: inits.append(rng.random(N)/N**.5 if False else rng.random(N))
    for p0 in inits:
        p=fw(M,p0); r=kkt(M,p)
        if r is not None: p,E=r
        else: E=float(p@(M@p))
        if E<best: best=E; bp=p
    return best,bp

print('scan a for M=I+aA:')
res=[]
for a in [0.0,0.05,0.1,0.15,0.18,0.2,0.22,0.25,0.3,0.4,0.5]:
    M=np.eye(27)+a*A
    E,bp=minE(M,40,1)
    res.append((a,1/E))
    print('a=%.3f  minE=%.6f  bound=%.6f  supp=%d'%(a,E,1/E,int((bp>1e-8).sum())),flush=True)
