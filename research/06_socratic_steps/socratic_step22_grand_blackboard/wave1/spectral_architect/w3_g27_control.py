"""w3_g27_control.py: G27 analogue of the mixed-Lovasz-Motzkin family + G0 flat-null control.

G27 = complement of Schlafli = SRG(27,10,1,5), theta=9, alpha=6, Theta<=7 (Haemers).
Analogue: L27 = I + a A27 with a chosen so that min_{p in Delta} p^T L27 p = 1/theta = 1/9 (a=0.2 from uniform),
Q27 = I + A27.  Mixed: M_{d,k}=L27^{otimes(d-k)} otimes Q27^{otimes k}; Psi_{d,k}=1/min p^T M p.
"""
import numpy as np, sys, math, json
sys.path.insert(0,'/home/callard/shannon/scripts')
from calibration_suite import build_g27

verts, A = build_g27()
A = np.asarray(A, float)
print('G27 n=',A.shape[0],'eigs=',np.round(np.linalg.eigvalsh(A),3), flush=True)

def fw(M, p0, iters=3000):
    p=p0.copy(); 
    for it in range(iters):
        g=M@p; E=float(p@g); j=int(np.argmin(g))
        if E-g[j]<1e-15*max(1,abs(E)): break
        den=E-2*g[j]+M[j,j]
        t=(E-g[j])/den if den>0 else 1.0
        t=min(1.0,max(0.0,t))
        p=(1-t)*p; p[j]+=t
    return p

def kkt_solve(M,p):
    S=np.where(p>1e-8)[0]
    if len(S)==0 or len(S)>200: return None
    Ms=M[np.ix_(S,S)]
    try: w=np.linalg.solve(Ms,np.ones(len(S)))
    except np.linalg.LinAlgError: return None
    if np.any(w<=0): return None
    w=w/w.sum(); q=np.zeros(M.shape[0]); q[S]=w
    E=float(q@(M@q)); return q,E

def simp_min(M, nstarts=200, seed=0):
    rng=np.random.default_rng(seed); N=M.shape[0]; best=1e9; bp=None
    for t in range(nstarts):
        p0=rng.dirichlet(np.ones(N)*0.3) if t%2==0 else (lambda: (lambda x: x/x.sum())(rng.random(N)))()
        p=fw(M,p0)
        r=kkt_solve(M,p)
        if r is not None: p,E=r
        else: E=float(p@(M@p))
        if E<best: best=E; bp=p
    return best,bp

L=np.eye(27)+0.2*A
Q=np.eye(27)+A
E0,_=simp_min(L,100,0); print('min p^T L27 p =',E0,' 1/E=',1/E0,' target theta=9', flush=True)
E1,bp1=simp_min(Q,200,1); print('min p^T Q27 p =',E1,' Psi_{1,1}=',1/E1, flush=True)
# d=2: M=L (x) Q and Q(x)Q
def kron_min(M,nstarts=60,seed=2):
    E,bp=simp_min(M,nstarts,seed); return E,bp
LQ=np.kron(L,Q); QQ=np.kron(Q,Q); LL=np.kron(L,L)
for nm,M in [('LQ',LQ),('QQ',QQ)]:
    E,bp=kron_min(M,60,3); print('G27',nm,'minE',E,'Psi',1/E, flush=True)
# save
json.dump(dict(E_L=float(E0),psi_11=float(1/E1),psi_LQ=None), open('results/w3_g27_control.json','w'), indent=1)
