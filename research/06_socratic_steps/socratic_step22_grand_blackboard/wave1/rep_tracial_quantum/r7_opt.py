
"""Round 7: push the feasible point upward (penalty L-BFGS on -N x0 + rho*phi)."""
import numpy as np, sys, time
from scipy.optimize import minimize
from scipy.linalg import qr
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S

n=4; N=7**4
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
xp=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_x.npy')
xp=xp-E.T@np.linalg.solve(E@E.T,E@xp)
x0=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_penalty_x.npy')
Q,_=qr(E.T, mode='full'); Z=Q[:,ne:]
pairs_cache=[S.svec_pairs(bl['m']) for bl in blocks]
def phigrad(x):
    ph=0.0; g=np.zeros(nt)
    for bl,prs in zip(blocks,pairs_cache):
        v=bl['bconst']+bl['B']@x; m=bl['m']; Bm=np.zeros((m,m))
        for kk,(i,j) in enumerate(prs):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
        w,V=np.linalg.eigh(Bm)
        neg=w<0
        if neg.any():
            ph+=float((w[neg]**2).sum())
            for k in np.nonzero(neg)[0]:
                vv=V[:,k]; q=np.empty(len(prs))
                for kk,(i,j) in enumerate(prs):
                    q[kk]=vv[i]*vv[j]*(1.0 if i==j else np.sqrt(2.0))
                g+=(2.0*w[k])*(q@bl['B'])
    return ph,g

z=Z.T@(x0-xp)
print('start val %.6f phi %.2e'%(N*x0[0], phigrad(x0)[0]),flush=True)
for rho in [1e2, 1e3, 1e4, 1e5, 1e6]:
    def fun(zz):
        xx=xp+Z@zz; ph,g=phigrad(xx)
        F=-N*xx[0]+rho*ph
        gF=Z.T@(g*rho - N*np.eye(1,nt,0)[0])
        return F,gF
    res=minimize(fun,z,method='L-BFGS-B',jac=True,options={'maxiter':400,'maxfun':800,'ftol':1e-30,'gtol':1e-14,'maxls':40})
    z=res.x; xx=xp+Z@z; ph,g=phigrad(xx)
    print('rho %.0e nit %d val %.6f phi %.3e (status %s)'%(rho,res.nit,N*xx[0],ph,res.message),flush=True)
    if ph<1e-16 and N*xx[0]>121.1521932:
        print('*** feasible point ABOVE theta^4:',N*xx[0]); break
    np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_opt_x.npy',xx)
    if ph>1e-12: break
xx=xp+Z@z; ph,_=phigrad(xx)
print('FINAL val %.8f phi %.3e'%(N*xx[0],ph))
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_opt_x.npy',xx)
