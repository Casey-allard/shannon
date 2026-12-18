
"""Round 7: penalty (L-BFGS) projection of tight-SCS x to the feasible set.
phi(x) = sum_blocks sum_{lambda_i<0} lambda_i^2 + penalty for rho2<0.  x = xp + Z z, E Z=0."""
import numpy as np, sys, time
from scipy.optimize import minimize
from scipy.linalg import qr
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S

n=4; N=7**4
t0=time.time(); od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
print('blocks %.1fs'%(time.time()-t0),flush=True)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
x_s=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_x.npy')
xp=x_s-E.T@np.linalg.solve(E@E.T,E@x_s)
# nullspace of E via QR of E^T
Q,_=qr(E.T, mode='full')   # 3192x3192
Z=Q[:,ne:]                # 3192 x (nt-ne)
print('Z',Z.shape,'E Z',np.max(np.abs(E@Z)),flush=True)

pairs_cache=[S.svec_pairs(bl['m']) for bl in blocks]
def phi_grad(x):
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
            # grad wrt svec v: sum 2*w_i * svec(V_i V_i^T)
            for k in np.nonzero(neg)[0]:
                vv=V[:,k]; q=np.empty(len(prs))
                for kk,(i,j) in enumerate(prs):
                    q[kk]=vv[i]*vv[j]*(1.0 if i==j else np.sqrt(2.0))
                g+= (2.0*w[k]) * (q@bl['B'])
    # rho2 nonneg penalty
    xx=x[1:1+nr2]
    negm=np.minimum(xx,0)
    ph+=100.0*float((negm**2).sum())
    g[1:1+nr2]+=200.0*negm
    return ph,g

z=np.zeros(nt-ne); prev=[None]
def fun(z):
    x=xp+Z@z
    ph,g=phi_grad(x)
    return ph, Z.T@g

itcount=[0]
def cb(zk):
    itcount[0]+=1
    if itcount[0]%20==0:
        x=xp+Z@zk; print('iter',itcount[0],'phi %.3e'%phi_grad(x)[0],'x0 %.6f'%x[0], 'val %.4f'%(N*x[0]), 't %.0f'%(time.time()-t0),flush=True)
print('phi(xp)=',phi_grad(xp)[0],flush=True)
res=minimize(fun,z,method='L-BFGS-B',jac=True,options={'maxiter':3000,'maxfun':6000,'ftol':1e-20,'gtol':1e-16,'maxls':50},callback=cb)
print('RESULT',res.status,res.message,'nit',res.nit,'fun',res.fun,flush=True)
xfin=xp+Z@res.x
print('final val %.6f'%(N*xfin[0]),'phi',phi_grad(xfin)[0])
ph2,_=phi_grad(xfin)
# compute block eigmin
mn=1e9
for bl,prs in zip(blocks,pairs_cache):
    v=bl['bconst']+bl['B']@xfin; m=bl['m']; Bm=np.zeros((m,m))
    for kk,(i,j) in enumerate(prs):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    mn=min(mn,np.linalg.eigvalsh(Bm).min())
print('block mineig %.3e'%mn,'eq %.1e'%np.max(np.abs(E@xfin)),'minrho2 %.3e'%xfin[1:1+nr2].min())
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_penalty_x.npy',xfin)
