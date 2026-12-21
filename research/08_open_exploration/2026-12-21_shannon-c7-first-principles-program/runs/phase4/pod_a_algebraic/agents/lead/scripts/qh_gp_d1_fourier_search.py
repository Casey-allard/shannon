"""Optimize d=1 translation-invariant G_p upper bound for Q_H: f supported on S0, f(0)=1,
minimize sum_chi |f_hat(chi)|^p. Value < theta(Q_H)=5.2167547 would refute theta-tightness."""
import numpy as np, math, json, os
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
THQ=5.216754752740535
# load S0
with open(os.path.join(HERE,'..','outputs','qh_basic.json')) as f: basic=json.load(f)
S0=[tuple(x) for x in basic['S0']]
S0=[s for s in S0 if s!=(0,0)]
M=len(S0); print('num free',M)
# build Fourier matrix chi(s) for s in S0 and all 49 chars
chars=[(a,b) for a in range(7) for b in range(7)]
w=np.exp(2j*math.pi/7)
Phi=np.array([[w**((a*s[0]+b*s[1])%7) for s in S0] for (a,b) in chars])  # 49 x M
# f = delta0 + b; f_hat = 1 + Phi b (since chi(0)=1)
def valgrad(x,p):
    b=x[:M]+1j*x[M:]
    F=1.0+Phi@b
    ab=np.abs(F); ab=np.maximum(ab,1e-15)
    val=float(np.sum(ab**p))
    # derivative wrt F: p |F|^{p-2} F = p F |F|^{p-2}; real gradient wrt Re/Im
    # d val = Re sum conj(g) dF where g = p |F|^{p-2} F
    g=p*(ab**(p-2))*F
    gb=Phi.conj().T@g   # derivative wrt b (complex): dval=2 Re? careful
    # val = sum |F|^p; d val = Re sum p |F|^{p-2} F * conj(dF) = Re sum conj(g) dF
    # dF=Phi db -> dval=Re (g^H Phi db)=Re ( (Phi^H g)^H db)
    grad_b=Phi.conj().T@g
    # for b=u+iv, dval=Re(grad_b^H (du+i dv)) = Re(conj(gb)^T? ) ; numpy: Re sum conj(gb) * (du+i dv)=Re(conj(gb))du - Im(conj(gb))dv? -> Re(gb)du + Im(gb)dv? 
    return val, np.concatenate([grad_b.real, grad_b.imag])
# gradient check
rng=np.random.default_rng(123)
x=rng.normal(0,0.3,size=2*M)
v,g=valgrad(x,0.5)
for idx in [0,5,M,M+7]:
    h=1e-6; xp=x.copy(); xm=x.copy(); xp[idx]+=h; xm[idx]-=h
    fd=(valgrad(xp,0.5)[0]-valgrad(xm,0.5)[0])/(2*h)
    print('gradcheck',idx,g[idx],fd,abs(g[idx]-fd))
out={}
for p in [0.005,0.02,0.05,0.1,0.2,0.5,0.8]:
    best=1e9; bx=None
    starts=[np.zeros(2*M)]
    for t in range(60):
        starts.append(rng.normal(0,rng.choice([0.1,0.3,1.0,3.0]),size=2*M))
    for x0 in starts:
        try:
            r=minimize(lambda z: valgrad(z,p), x0, jac=True, method='L-BFGS-B', options={'maxiter':1500,'ftol':1e-15,'gtol':1e-10})
            if r.fun<best: best=r.fun; bx=r.x.copy()
        except Exception: pass
    out[str(p)]={'best':float(best),'below_theta_Q':bool(best<THQ)}
    print('p',p,'best G_p d1 circ',best,'thetaQ',THQ,'below?',best<THQ,flush=True)
    if bx is not None:
        np.save(os.path.join(OUT,f'qh_gp_d1_fourier_best_p{p}.npy'),bx)
with open(os.path.join(OUT,'qh_gp_d1_fourier_search.json'),'w') as f: json.dump(out,f,indent=1)
