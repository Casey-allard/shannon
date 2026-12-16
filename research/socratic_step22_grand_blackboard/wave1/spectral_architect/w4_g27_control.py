"""w4_g27_control.py — Round 4: missing G27 positive control for H22-015 mixed Lovasz-Motzkin.

G27 = complement of Schlafli, SRG(27,10,1,5): alpha=6, theta=9, Theta<=7 (Haemers).
Analogue of L_{u1}: L27 = I + a A27 with a=0.2; uniform p gives (1+10a)/27=1/9=1/theta(G27),
and min_p p^T L27 p = 1/9 (multistart FW: 0.111111).  Q27 = I + A27.
Mixed analogue: M_{d,k}=L27^{otimes(d-k)} otimes Q27^{otimes k}; Psi_{d,k}(G27)=1/min_{p in Delta} p^T M p.
Values checked against: theta=9 (must be >=), alpha=6 (must be <=? Psi>=alpha), Haemers 7 target.
"""
import sys, numpy as np, json, time
sys.path.insert(0,'/home/callard/shannon/scripts')
from calibration_suite import build_g27
verts,A=build_g27(); A=np.asarray(A,float)
n=27
L=np.eye(n)+0.2*A
Q=np.eye(n)+A

def fw(M,p0,iters=3000):
    p=np.maximum(p0.copy(),0); p/=p.sum()
    for it in range(iters):
        g=M@p; E=float(p@g); j=int(np.argmin(g))
        if E-g[j] < 1e-14*max(1.0,abs(E)): break
        den=E-2*g[j]+M[j,j]
        t=(E-g[j])/den if den>1e-18 else 1.0
        p=(1-t)*p; p[j]+=t
    return p

def kkt_dense(M,p):
    S=np.where(p>1e-9)[0]
    if len(S)==0 or len(S)>150: return None
    Ms=M[np.ix_(S,S)]
    try: w=np.linalg.solve(Ms,np.ones(len(S)))
    except np.linalg.LinAlgError: return None
    if np.any(w<=0): return None
    w=w/w.sum(); q=np.zeros(M.shape[0]); q[S]=w
    return q,float(q@(M@q))

def minE_dense(M, nstarts=80, seed=0):
    rng=np.random.default_rng(seed); N=M.shape[0]; best=1e9; bp=None
    starts=[np.ones(N)/N]
    for t in range(nstarts):
        starts.append(rng.dirichlet(np.ones(N)*0.3) if t%2==0 else rng.random(N))
    for p0 in starts:
        p=fw(M,p0); r=kkt_dense(M,p)
        if r is not None: p,E=r
        else: E=float(p@(M@p))
        if E<best: best=E; bp=p
    return best,bp

# d=1
res={}
E10,bp10=minE_dense(L,60,1); print('G27 Psi_{1,0} =',1/E10,' (theta=9)',flush=True)
E11,bp11=minE_dense(Q,80,2); print('G27 Psi_{1,1} =',1/E11, ' support',int((bp11>1e-8).sum()),flush=True)
res['psi_10']=1/E10; res['psi_11']=1/E11

# d=2 via structure: (A x B) vec = A X B^T
for nm,(Aa,Bb) in [('00',(L,L)),('10',(L,Q)),('11',(Q,Q))]:
    X0=...
    def mv(p):
        X=p.reshape(n,n); return (Aa@X@Bb.T).ravel()
    # FW using mv
    def fw_mv(p0,iters=3000):
        p=np.maximum(p0.copy(),0); p/=p.sum()
        # need diagonal of M: diag(A)*diag(B) = 1 everywhere (both have diag 1) -> M_jj=1
        for it in range(iters):
            g=mv(p); E=float(p@g); j=int(np.argmin(g))
            if E-g[j]<1e-14*max(1.0,abs(E)): break
            den=E-2*g[j]+1.0
            t=(E-g[j])/den if den>1e-18 else 1.0
            t=min(1.0,max(0.0,t)); p=(1-t)*p; p[j]+=t
        return p
    rng=np.random.default_rng(7); best=1e9; bp=None
    starts=[np.ones(n*n)/(n*n)]
    for t in range(40):
        starts.append(rng.dirichlet(np.ones(n*n)*0.3) if t%2==0 else rng.random(n*n))
    for p0 in starts:
        p=fw_mv(p0); E=float(p@mv(p))
        if E<best: best=E; bp=p
    print('G27 Psi_{2,%d} = %.6f  (theta^2=81)'%(int(nm[1]),1/best),flush=True)
    res['psi_2'+nm[1]]=1/best

json.dump(res, open('results/w4_g27_control.json','w'), indent=1)
print(res)
