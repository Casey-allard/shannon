import numpy as np, json, math, time
from scipy.optimize import linprog, minimize
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); TH=THETA**4
meta=json.load(open(HERE+'/meta4.json')); ty=meta['ty']; i0=meta['i0']; em=np.array(meta['em'],bool)
G=np.load(HERE+'/G4.npy'); D=np.load(HERE+'/N4.npy'); n=35
S=np.load(HERE+'/d4_cert_S.npy'); lam=np.load(HERE+'/d4_cert_lam.npy'); P=np.load(HERE+'/d4_cert_P.npy'); N=np.load(HERE+'/d4_cert_N.npy')
print('S shape',S.shape,'lam', [round(float(x),6) for x in lam if x>1e-5], 'sumlam', lam.sum())
As=np.stack([G@np.diag(a)@G.T for a in S]); Dinv=np.diag(1.0/D); THD=TH*Dinv
M=sum(lam[i]*(As[i]-THD) for i in range(len(S)))
print('P mineig', np.linalg.eigvalsh((P+P.T)/2)[0], 'N min', N.min(), 'resid', np.abs(P+N-M).max(), '|P+N-M|max',np.abs(P+N-M).max())
# LP feasibility of S
for i,a in enumerate(S):
    va=float(G[i0]@a); vmin=float((G[np.array([m for m in range(n) if m!=i0])]@a).min()); amin=float(a.min())
    if i<3 or va<0.999 or vmin<-1e-9 or amin<-1e-12: print(' Sq',i,'a_i0',va,'min Ga',vmin,'min a',amin)
# trivial row check
triv = [i for i in range(n) if np.allclose(G[i],1.0)]
print('all-one rows:', triv)
for t in triv:
    q=np.zeros(n); q[t]=1.0; K=(q@G)**2
    print('  q=e',t,'lp max', max(float(K@a) for a in S), 'theta4', TH, 'D',D[t], 'ratio', max(float(K@a) for a in S)/TH)
# random Dirichlet checks; compare max over S and LPmax
rng=np.random.default_rng(1)
A_ub=-G[np.array([m for m in range(n) if m!=i0])]; b_ub=np.zeros(n-1); E=np.eye(n)[i0][None,:]; beq=np.array([1.0]); bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
best=(1e9,None)
for alpha in (0.3,1.0,3.0):
    for _ in range(500):
        q=rng.dirichlet(np.ones(n)*alpha); den=float(q@Dinv@q); v=float(np.einsum('i,nij,j->n',q,As,q).max()/den)
        if v<best[0]: best=(v,q)
print('random Dirichlet min ratio (over S)', best[0], 'theta4', TH)
if best[0]<TH:
    q=best[1]; K=(q@G)**2; r=linprog(-K,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=beq,bounds=bounds,method='highs'); print(' LPmax at best q', -r.fun, 'vs theta4 qDinvq', TH*float(q@Dinv@q))
# local optimization over q = softmax(z) for violations of the S-certificate
def ratio(z):
    z=np.clip(z,-50,50); q=np.exp(z-z.max()); q=q/q.sum(); den=float(q@Dinv@q); return float(np.einsum('i,nij,j->n',q,As,q).max()/den)
starts=[np.log(best[1]+1e-12)]+[rng.normal(0,2.0,n) for _ in range(10)]
bestloc=1e9
for z0 in starts:
    rr=minimize(ratio,z0,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-10,'fatol':1e-12})
    if rr.fun<bestloc: bestloc=rr.fun; zb=rr.x
print('local min ratio (over S)', bestloc, 'theta4', TH)
if bestloc<TH-1e-7:
    z=np.clip(zb,-50,50); q=np.exp(z-z.max()); q/=q.sum(); K=(q@G)**2; r=linprog(-K,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=beq,bounds=bounds,method='highs'); print('LPmax',-r.fun,'bound',TH*float(q@Dinv@q)); np.save(HERE+'/d4_violating_q.npy',q)
# d3 sanity: run same construction using our G3/N3
meta3=json.load(open(HERE+'/meta3.json')); ty3=meta3['ty']; i03=meta3['i0']; em3=np.array(meta3['em'],bool)
G3=np.load(HERE+'/G3.npy'); N3=np.load(HERE+'/N3.npy'); TH3=THETA**3; n3=20; i03=int(i03)
Drows3=np.array([m for m in range(n3) if m!=i03]); E3=np.eye(n3)[i03][None,:]; bounds3=[(0.0,0.0) if em3[i] else (0.0,None) for i in range(n3)]
rng=np.random.default_rng(0)
S3=[]; D3i=np.diag(1.0/N3)
def lp3(K):
    r=linprog(-K,A_ub=-G3[Drows3],b_ub=np.zeros(n3-1),A_eq=E3,b_eq=beq,bounds=bounds3,method='highs'); return r.x if r.status==0 else None
for t in range(16): S3.append(lp3(np.ones(n3) if t==0 else rng.normal(size=n3)))
S3=[s for s in S3 if s is not None]
import cvxpy as cp
As3=[G3@np.diag(a)@G3.T for a in S3]; k=len(As3)
lamv=cp.Variable(k, nonneg=True); Pv=cp.Variable((n3,n3), PSD=True); Nv=cp.Variable((n3,n3), nonneg=True)
Mv=sum(lamv[i]*(As3[i]-TH3*D3i) for i in range(k))
pr=cp.Problem(cp.Minimize(0),[cp.sum(lamv)==1, Mv==Pv+Nv]); pr.solve(solver=cp.CLARABEL)
print('d3 sanity DNN status', pr.status, 'lambda>1e-4', [round(float(x),4) for x in np.asarray(lamv.value).ravel() if x>1e-4])
if lamv.value is not None: print(' d3 P mineig', np.linalg.eigvalsh((Pv.value+Pv.value.T)/2)[0], 'N min', Nv.value.min())