import numpy as np, json, math, time, sys
from scipy.optimize import linprog
import cvxpy as cp
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); TH=THETA**4
meta=json.load(open(HERE+'/meta4.json')); ty=meta['ty']; i0=meta['i0']; em=np.array(meta['em'],bool)
G=np.load(HERE+'/G4.npy'); D=np.load(HERE+'/N4.npy'); n=35
Drows=np.array([m for m in range(n) if m!=i0]); E=np.eye(n)[i0][None,:]; beq=np.array([1.0])
A_ub=-G[Drows]; b_ub=np.zeros(len(Drows)); bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
Dinv=np.diag(1.0/D)
def lp_at(K):
    r=linprog(-K,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=beq,bounds=bounds,method='highs')
    return r.x if r.status==0 else None
rng=np.random.default_rng(0)
S=[lp_at(np.ones(n))]
for t in range(15):
    S.append(lp_at(rng.normal(size=n)))
S=[s for s in S if s is not None]
uniq=[]
for s in S:
    if not any(np.allclose(s,u,atol=1e-7) for u in uniq): uniq.append(s)
S=uniq; print('|S|',len(S))
As=[G@np.diag(a)@G.T for a in S]
def dnn_cert(As):
    k=len(As); lam=cp.Variable(k, nonneg=True); P=cp.Variable((n,n), PSD=True); N=cp.Variable((n,n), nonneg=True)
    M=sum(lam[i]*(As[i]-TH*Dinv) for i in range(k))
    prob=cp.Problem(cp.Minimize(0),[cp.sum(lam)==1, M==P+N])
    prob.solve(solver=cp.CLARABEL)
    return prob.status, (None if lam.value is None else np.asarray(lam.value).ravel()), P.value, N.value
t0=time.time()
st,lam,P,N=dnn_cert(As)
print('DNN status', st, 'time', round(time.time()-t0,1))
if lam is not None:
    print('support', [(i,round(float(lam[i]),5)) for i in range(len(S)) if lam[i]>1e-5])
    M=sum(lam[i]*(As[i]-TH*Dinv) for i in range(len(S)))
    print('P mineig', np.linalg.eigvalsh((P+P.T)/2)[0], 'N min', N.min(), 'resid', np.abs(P+N-M).max())
    np.save(HERE+'/d4_cert_lam.npy', lam); np.save(HERE+'/d4_cert_P.npy', P); np.save(HERE+'/d4_cert_N.npy', N)
    np.save(HERE+'/d4_cert_S.npy', np.array(S))
else:
    print('no lambda; need cutting plane')
np.save(HERE+'/d4_init_S.npy', np.array(S))