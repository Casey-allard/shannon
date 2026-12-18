"""Follow-up to r2: interior tangent direction via epsilon-strict LP."""
import numpy as np, sys, time
from scipy.linalg import qr
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from r3_sdp_min import svec_pairs
BASE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/'
OUT='/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/representation_theorist/'
n=4; N=7**4
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; ne=len(od['eqs']); nr2=od['nr2']
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
Q,_=qr(E.T, mode='full'); Z=Q[:,ne:]
x=np.load(BASE+'r7_penalty_x.npy').copy()
pairs_cache=[svec_pairs(bl['m']) for bl in blocks]
def eigs_of(xx):
    out=[]
    for bl,prs in zip(blocks,pairs_cache):
        v=bl['bconst']+bl['B']@xx; m=bl['m']; Bm=np.empty((m,m))
        for kk,(i,j) in enumerate(prs):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2.0)
        out.append(np.linalg.eigh(Bm))
    return out
def phi(xx):
    return sum(float((w[w<0]**2).sum()) for w,V in eigs_of(xx))
ev=eigs_of(x); rows=[]
for bi,(bl,prs) in enumerate(zip(blocks,pairs_cache)):
    w,V=ev[bi]
    for k in np.nonzero(w<1e-9)[0]:
        vv=V[:,k]; q=np.empty(len(prs))
        for kk,(i,j) in enumerate(prs): q[kk]=vv[i]*vv[j]*(1.0 if i==j else np.sqrt(2.0))
        rows.append(((q@bl['B'])@Z, float(q@(bl['bconst']+bl['B']@x)), bi, k, float(w[k])))
print('active rows',len(rows),flush=True)
A=np.array([r[0] for r in rows]); bvec=np.array([r[1] for r in rows])
print('min bvec',bvec.min(),'eig vals',[r[4] for r in rows][:20],flush=True)
c=Z[0,:].copy()
for eps in [0.0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4]:
    R=0.05
    lb=-R/np.sqrt(Z.shape[1])*np.ones(Z.shape[1]); ub=-lb
    # inequality A d >= eps  ->  -A d <= -eps
    res=linprog(-c, A_ub=-A, b_ub=-eps*np.ones(len(rows)), bounds=list(zip(lb,ub)), method='highs')
    if res.success:
        d=res.x; gain=float(c@d); sl=A@d
        print('eps %.0e gain %.3e min slack %.2e'%(eps,gain,sl.min()),flush=True)
        # test step
        for t in [1.0,0.5,0.25,0.1,0.03,0.01]:
            y=x+Z@(t*d); py=phi(y)
            print('   t %.2f phi %.2e val %.4f'%(t,py,N*y[0]),flush=True)
            if py<1e-24:
                np.save(OUT+'r2_slp_x.npy',y); print('ACCEPT'); break
    else:
        print('eps %.0e LP infeasible %s'%(eps,res.message),flush=True)
