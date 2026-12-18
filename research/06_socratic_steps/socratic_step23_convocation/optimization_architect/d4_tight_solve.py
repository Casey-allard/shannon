import numpy as np, json, math, time
import cvxpy as cp
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect'
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); TH=THETA**4
meta=json.load(open(HERE+'/meta4.json')); i0=meta['i0']; n=35
G=np.load(HERE+'/G4.npy'); D=np.load(HERE+'/N4.npy')
S=np.load(HERE+'/d4_cert_S.npy'); lam0=np.load(HERE+'/d4_cert_lam.npy')
sup=np.where(lam0>1e-6)[0]; print('sup',sup)
As=[G@np.diag(S[i])@G.T for i in sup]; Dinv=np.diag(1.0/D); k=len(sup)
for tol in (1e-9,1e-11,1e-12):
    lam=cp.Variable(k, nonneg=True); P=cp.Variable((n,n), PSD=True); N=cp.Variable((n,n), nonneg=True)
    M=sum(lam[i]*(As[i]-TH*Dinv) for i in range(k))
    pr=cp.Problem(cp.Minimize(0),[cp.sum(lam)==1, M==P+N])
    try:
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_iter=500)
    except Exception as e:
        print('err',e); continue
    print('tol',tol,pr.status)
    if lam.value is not None:
        lv=np.asarray(lam.value).ravel(); pv=P.value; nv=N.value
        mv=sum(lv[i]*(As[i]-TH*Dinv) for i in range(k))
        print('  lam',lv,'Pmineig',np.linalg.eigvalsh((pv+pv.T)/2)[0],'Nmin',nv.min(),'resid',np.abs(pv+nv-mv).max())
        if pr.status in ('optimal','optimal_inaccurate'):
            np.save(HERE+'/d4_cert2_lam.npy',lv); np.save(HERE+'/d4_cert2_P.npy',pv); np.save(HERE+'/d4_cert2_N.npy',nv); np.save(HERE+'/d4_cert2_S.npy',S[sup])
