"""06: mixed Lovasz-Motzkin kernel Psi_{d,k} -- independent small computation.

M_{d,k}(beta) = L_{u1}^{\otimes(d-k)} \otimes (I + beta A(C7))^{\otimes k},
   L_{u1} = I + u1 A(C7),  u1 = 1/(2 cos(pi/7)).
Psi_{d,k} = 1 / min_{p in Delta} p^T M p.
Reproduce record values and probe theta -> log Theta_mix(theta) (affineness question).
"""
import json, math, itertools, time
import numpy as np

U1_7 = 1.0/(2.0*math.cos(math.pi/7.0))
U1_5 = 1.0/(2.0*math.cos(math.pi/5.0))
TH7 = 7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def mat(q, off):
    M=np.zeros((q,q)); 
    for i in range(q):
        M[i,i]=1.0; M[i,(i+1)%q]=off; M[i,(i-1)%q]=off
    return M

def apply_mixed(p, d, k, beta=1.0, q=7, u1=None):
    if u1 is None: u1=U1_7 if q==7 else U1_5
    L=mat(q,u1); Q=mat(q,beta)
    X=p.reshape((q,)*d)
    for ax in range(d):
        M = L if ax < d-k else Q
        X=np.tensordot(M, X, axes=([1],[ax]))
        X=np.moveaxis(X,0,ax)
    return X.reshape(-1)

def energy(p, d, k, beta=1.0, q=7):
    return float(p @ apply_mixed(p,d,k,beta,q))

def minimize(d,k,beta=1.0,q=7,seed=0,max_iter=4000,verbose=False):
    rng=np.random.default_rng(seed)
    N=q**d
    p=np.ones(N)/N
    # small random perturbation
    p=p*(1+0.02*rng.normal(size=N)); p/=p.sum()
    best=(energy(p,d,k,beta,q),p.copy())
    for it in range(max_iter):
        g=apply_mixed(p,d,k,beta,q); E=float(p@g); j=int(np.argmin(g))
        # Frank-Wolfe exact line search along e_j
        den=1.0-2.0*g[j]+E
        t=np.clip((E-g[j])/den, 0, 1) if den>0 else 1.0
        if t<1e-14: break
        p=(1-t)*p; p[j]+=t
        E2=float(p@g)  # quadratic exact: not exactly E at new p but fine (monitor via full)
        if it%200==0:
            E=energy(p,d,k,beta,q); 
            if E<best[0]: best=(E,p.copy())
    E=energy(p,d,k,beta,q)
    if E<best[0]: best=(E,p.copy())
    return 1.0/best[0], best[1], best[0]

out={}
# --- G1 calibration: C5, d=2,k=1 and d=3,k=1,2 (record: Psi_{d,k}(C5)=5^{d/2} on even d) ---
for (d,k) in [(2,1),(3,1),(3,2),(4,2)]:
    psi,p,E=minimize(d,k,1.0,5,seed=1,max_iter=2500)
    out[f"C5_{d}_{k}"]=dict(psi=psi, root=psi**(1.0/d), target=5**(d/2.0) if d%2==0 else None)
    print("C5 d,k=",d,k,"Psi=%.9f root=%.9f"%(psi,psi**(1.0/d)), flush=True)

# --- C7 values: beta=1 ---
for (d,k) in [(2,1),(3,1),(3,2),(4,2),(4,3),(4,1)]:
    t0=time.time(); psi,p,E=minimize(d,k,1.0,7,seed=42,max_iter=6000)
    out[f"C7_{d}_{k}_b1"]=dict(psi=psi, root=psi**(1.0/d), beta=1.0)
    print("C7 d,k=",d,k,"beta=1 Psi=%.6f root=%.6f  (%.1fs)"%(psi,psi**(1.0/d),time.time()-t0), flush=True)

# --- beta_inf for a couple of cells: beta=1/u1=2cos(pi/7) ---
for (d,k) in [(2,1),(3,1),(3,2),(4,2),(4,3)]:
    beta=1.0/U1_7
    psi,p,E=minimize(d,k,beta,7,seed=7,max_iter=6000)
    out[f"C7_{d}_{k}_binf"]=dict(psi=psi, root=psi**(1.0/d), beta=beta)
    print("C7 d,k=",d,k,"beta=1/u1 Psi=%.6f root=%.6f"%(psi,psi**(1.0/d)), flush=True)

out["u1_7"]=U1_7; out["theta7"]=TH7
json.dump(out, open("results/06_theta_mix.json","w"), indent=1)
# affineness numbers
print()
print("theta7=%.9f  u1=%.9f"%(TH7,U1_7))
for k,v in out.items():
    if isinstance(v,dict) and "root" in v:
        d=int(k.split("_")[-3]); kk=int(k.split("_")[-2])
        theta=kk/d
        print(k,"theta=%.3f root=%.6f"%(theta,v["root"]))
