"""Step 23 / representation_theorist: boundary SLP to push the valid n=4 tracial feasible point xf
toward a point above theta^4=121.152193.

Linearises every PSD block at xf via its active nullspace and solves an LP for a feasible
direction that increases x0 (trust-region bounded).  Iterates.  3192 vars; 38 blocks."""
import numpy as np, sys, time
from scipy.linalg import qr
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from r3_sdp_min import svec_pairs

BASE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/'
OUT='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/representation_theorist/'
n=4; N=7**4; TH4=121.152193
t0=time.time()
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
Q,_=qr(E.T, mode='full'); Z=Q[:,ne:]
print('setup %.1fs Z %s'%(time.time()-t0,Z.shape),flush=True)
x=np.load(BASE+'r7_penalty_x.npy').copy()
pairs_cache=[svec_pairs(bl['m']) for bl in blocks]
def eigs_of(xx):
    res=[]
    for bl,prs in zip(blocks,pairs_cache):
        v=bl['bconst']+bl['B']@xx; m=bl['m']; Bm=np.empty((m,m))
        for kk,(i,j) in enumerate(prs):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2.0)
        w,V=np.linalg.eigh(Bm); res.append((w,V))
    return res
def phi(xx):
    ph=0.0; mn=1e30
    for w,V in eigs_of(xx):
        neg=w<0; ph+=float((w[neg]**2).sum()); mn=min(mn,float(w.min()))
    return ph,mn
def active_rows(xx, tol=1e-9):
    # q vectors for eigenvectors with eigenvalue < tol
    rows=[]; nact=0
    ev=eigs_of(xx)
    for bi,(bl,prs) in enumerate(zip(blocks,pairs_cache)):
        w,V=ev[bi]
        for k in np.nonzero(w<tol)[0]:
            vv=V[:,k]; q=np.empty(len(prs))
            for kk,(i,j) in enumerate(prs):
                q[kk]=vv[i]*vv[j]*(1.0 if i==j else np.sqrt(2.0))
            a=(q@bl['B'])@Z                       # coefficient of w in q.(B(x+Z w))
            b=q@(bl['bconst']+bl['B']@xx)          # current value (>= -1e-15)
            rows.append((a,-b)); nact+=1
    return rows,nact
print('start val %.6f phi %.2e'%(N*x[0],phi(x)[0]),flush=True)
R=0.05
for it in range(30):
    ph,mn=phi(x)
    rows,nact=active_rows(x)
    if nact==0: print('no active rows'); break
    A=np.array([r[0] for r in rows]); b=np.array([r[1] for r in rows])
    c=Z.T[:,0:1].ravel()   # objective coefficient: e0^T Z w = Z[0,:]@w
    c=np.zeros(Z.shape[1]); c[:]=Z[0,:]
    # trust region L2: ||w|| <= R  via quadratic not LP; use box |w|<=R/sqrt(d)
    lb=-R/np.sqrt(Z.shape[1])*np.ones(Z.shape[1]); ub=-lb
    res=linprog(-c, A_ub=A, b_ub=b, bounds=list(zip(lb,ub)), method='highs')
    if not res.success: print('LP fail',res.message); break
    w=res.x; objpred=float(c@w)
    print('it %d nact %d val %.6f LPgain %.3e'%(it,nact,N*x[0],objpred),flush=True)
    if objpred<=1e-12: print('no LP improvement -> local boundary optimum at xf'); break
    # line search: accept largest t with phi==0 (or best phi)
    best=None
    for t in [1.0,0.5,0.25,0.125,0.0625,0.03125,0.015625,0.0078125]:
        y=x+Z@(t*w); py,my=phi(y)
        if py<1e-26:
            best=(t,y); break
        if best is None or py<best[0]: pass
    if best is None:
        # use tiny step that decreases phi most
        for t in [1e-3,1e-4,1e-5]:
            y=x+Z@(t*w); py,my=phi(y); print('  t %.0e phi %.2e val %.4f'%(t,py,N*y[0]),flush=True)
        print('line search failed'); break
    t,y=best; x=y
    print('  accepted t %.4f val %.6f phi %.1e'%(t,N*x[0],phi(x)[0]),flush=True)
    np.save(OUT+'r2_slp_x.npy',x)
    if N*x[0]>TH4:
        print('*** FEASIBLE POINT ABOVE THETA^4:',N*x[0]); break
print('final val %.6f phi %.2e mn %.2e'%(N*x[0],phi(x)[0],phi(x)[1]),flush=True)
np.save(OUT+'r2_slp_x.npy',x)
print('elapsed %.0fs'%(time.time()-t0))
