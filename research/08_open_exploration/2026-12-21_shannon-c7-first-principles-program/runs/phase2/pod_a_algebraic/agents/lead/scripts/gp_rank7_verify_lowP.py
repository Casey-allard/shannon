"""Regenerate the lead random-start low-pseudodet rank-7 d=2 samples (seed 42) and inspect
M^2-2M residual and exact constraint residuals."""
import numpy as np, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gp_rank7_manifold import constraints, jac, pack, M_of, svals
from scipy.optimize import least_squares
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); os.makedirs(OUT,exist_ok=True)
rng=np.random.default_rng(42)
want={4,11,26}; recs={}
for t in range(27):
    scale=rng.choice([0.3,1.0,2.0,5.0])
    U=rng.normal(0,scale,size=(14,7)); V=rng.normal(0,scale,size=(14,7))
    if t not in want: continue
    z=pack(U,V)
    sol=least_squares(constraints,z,jac=jac,method='trf',max_nfev=250,ftol=1e-12,xtol=1e-12,gtol=1e-12)
    M=M_of(sol.x); sv=np.sort(svals(M))[::-1]
    cn=float(np.max(np.abs(constraints(sol.x))))
    m2=float(np.max(np.abs(M@M-2*M)))
    # check exact affine residual of M directly
    diag_err=0.0; nonedge_err=0.0
    for a in range(7):
        diag_err=max(diag_err,float(np.max(np.abs(M[2*a:2*a+2,2*a:2*a+2]-np.eye(2)))))
    for a in range(7):
        for b in range(a+1,7):
            if (b-a)%7 in (2,3):
                nonedge_err=max(nonedge_err,float(np.max(np.abs(M[2*a:2*a+2,2*b:2*b+2]))))
                nonedge_err=max(nonedge_err,float(np.max(np.abs(M[2*b:2*b+2,2*a:2*a+2]))))
    recs[t]={'constraint_max':cn,'diag_err':diag_err,'nonedge_err':nonedge_err,'P':float(np.prod(sv[:7])),'svals':[float(x) for x in sv[:8]],'M2_minus_2M_max':m2}
    print('trial',t,recs[t],flush=True)
    np.save(os.path.join(OUT,f'rank7_lowP_trial{t}_M.npy'),M)
with open(os.path.join(OUT,'rank7_lowP_verify.json'),'w') as f: json.dump(recs,f,indent=1)
