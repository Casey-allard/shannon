"""Step 23 / representation_theorist: x0-homotopy continuation for the n=4 tracial SDP.

Predictor: move x0 up by Delta along the equality-nullspace projected-gradient direction.
Corrector: L-BFGS on phi(x)=sum_blocks sum_{lambda<0} lambda^2 in the affine slice
           E x = 0, x0 = target.  If phi -> ~0 we have a VALID feasible point at the new x0.
Go above theta^4=121.152193 if possible."""
import numpy as np, sys, time
from scipy.optimize import minimize
from scipy.linalg import qr
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from r3_sdp_min import svec_pairs

BASE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/'
OUT='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/representation_theorist/'
n=4; N=7**4; TH4=121.1521932052919
t0=time.time()
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
# slice: E x = 0 and x0 fixed.  Z = nullspace(E); Z0 = nullspace of [E;e0].
Q,_=qr(E.T, mode='full'); Z=Q[:,ne:]
F=np.vstack([E,np.eye(1,nt,0)[0]])
Q2,_=qr(F.T, mode='full'); Z0=Q2[:,ne+1:]
print('setup %.1fs dims Z %s Z0 %s'%(time.time()-t0,Z.shape,Z0.shape),flush=True)
pairs_cache=[svec_pairs(bl['m']) for bl in blocks]
def phigrad(xx):
    ph=0.0; g=np.zeros(nt)
    for bl,prs in zip(blocks,pairs_cache):
        v=bl['bconst']+bl['B']@xx; m=bl['m']; Bm=np.empty((m,m))
        for kk,(i,j) in enumerate(prs):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2.0)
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
def mineig(xx):
    mn=1e30
    for bl in blocks:
        v=bl['bconst']+bl['B']@xx; m=bl['m']; Bm=np.empty((m,m)); prs=svec_pairs(m)
        for kk,(i,j) in enumerate(prs):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2.0)
        mn=min(mn,float(np.linalg.eigvalsh(Bm).min()))
    return mn

x=np.load(OUT+'r4_homotopy_x.npy').copy()
c=float(N*x[0]); ds=Z.T@np.eye(1,nt,0)[0]
print('start c %.6f phi %.2e mineig %.2e'%(c,phigrad(x)[0],mineig(x)),flush=True)
np.save(OUT+'r4_homotopy_x.npy',x)

def correct(x_start, ctarget, maxiter=500):
    # affine slice param: x = x_start + Z0 u ; requires x_start in slice (x0 = ctarget)
    # build starting u=0
    def fun(u):
        xx=x_start+Z0@u; ph,g=phigrad(xx); return ph, Z0.T@g
    res=minimize(fun, np.zeros(Z0.shape[1]), method='L-BFGS-B', jac=True,
                 options={'maxiter':maxiter,'maxfun':2*maxiter,'ftol':1e-30,'gtol':1e-16,'maxls':40})
    xx=x_start+Z0@res.x; ph=phigrad(xx)[0]
    return xx, ph, res.nit

Delta=5e-5
fail=0
for it in range(120):
    if c>=TH4: print('*** ABOVE theta^4 at c=%.6f'%c); break
    ct=c+Delta                          # ct in N*x0 units
    x0t=ct/N
    # predictor: move x0 by (x0t - x[0]) via Z-direction
    w=Z.T@np.eye(1,nt,0)[0]; w=w/(w@w)*(x0t - x[0])
    xtrial=x+Z@w
    # enforce slice exactly: x0 := ct (already), E x =0 (Z has it)
    xx,ph,nit=correct(xtrial, ct)
    ok = (ph < 1e-24) and (mineig(xx)>-1e-12)
    print('it %d target %.6f -> phi %.2e nit %d mineig %.2e Delta %.1e %s'%(it,N*ct,ph,nit,mineig(xx),Delta,'ACCEPT' if ok else 'fail'),flush=True)
    if ok:
        x=xx; c=ct; np.save(OUT+'r4_homotopy_x.npy',x)
        Delta=min(Delta*1.6, 5e-3); fail=0
    else:
        fail+=1; Delta*=0.5
        if Delta < 1e-8 or fail>20: print('stalled: Delta %.2e c %.6f'%(Delta,c)); break
print('FINAL c %.6f (theta4 %.6f) phi %.2e mineig %.2e  elapsed %.0fs'%(c,TH4,phigrad(x)[0],mineig(x),time.time()-t0),flush=True)
np.save(OUT+'r4_homotopy_x.npy',x)