
"""Round 7: cutting-plane LP repair of the tight-SCS x -> search for a VALID feasible point.
SDP: max N*rho1 s.t. block(x)=bconst+B x >=0, E x=0, rho2>=0.
Outer approximation: add linear cuts v^T block(x) v >= 0 from negative eigenvectors; solve LP (HiGHS)."""
import numpy as np, sys, time
from scipy.optimize import linprog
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
# precompute block matrix eval
def blockmats(x):
    out=[]
    for bl in blocks:
        v=bl['bconst']+bl['B']@x; m=bl['m']; Bm=np.zeros((m,m))
        for kk,(i,j) in enumerate(S.svec_pairs(m)):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
        out.append(Bm)
    return out
cuts=[]  # list (blk, v)
def add_cuts_from(x):
    cnt=0
    for bi,bl in enumerate(blocks):
        Bm=blockmats(x)[bi] if False else None
    Bms=blockmats(x)
    for bi,(bl,Bm) in enumerate(zip(blocks,Bms)):
        w,V=np.linalg.eigh(Bm)
        for k in range(len(w)):
            if w[k]<-1e-9:
                cuts.append((bi,V[:,k].copy())); cnt+=1
    return cnt

cnt=add_cuts_from(xp); print('initial cuts',cnt,'from xp',flush=True)
# bounds
bounds=[(0.0,1.0)]*(1+nr2)+[(-1.0,1.0)]*(nt-1-nr2)
obj=np.zeros(nt); obj[0]=-float(N)
best=None
for it in range(120):
    rows=[]; rhs=[]
    for (bi,v) in cuts:
        bl=blocks[bi]; m=bl['m']
        # q = svec(vv^T) in our ordering
        q=np.empty(len(S.svec_pairs(m)))
        for kk,(i,j) in enumerate(S.svec_pairs(m)):
            q[kk]=v[i]*v[j]*(1.0 if i==j else np.sqrt(2.0))
        a=q@bl['B']; b0=float(q@bl['bconst'])
        rows.append(-a); rhs.append(b0)   # -(a x) <= b0
    A_ub=np.array(rows); b_ub=np.array(rhs)
    res=linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=E, b_eq=np.zeros(ne), bounds=bounds, method='highs')
    if res.status!=0:
        print('LP status',res.status,res.message); break
    x=res.x; val=N*x[0]
    Bms=blockmats(x)
    mine=min(np.linalg.eigvalsh(B).min() for B in Bms)
    print('it %d: LP val %.4f  block mineig %.3e  ncgo %.1fs'%(it,val,mine,time.time()-t0),flush=True)
    if mine>=-1e-9:
        print('FEASIBLE at it',it,'val',val,'rho1',x[0]); best=x; break
    # add cuts from worst blocks
    added=0
    for bi,(bl,Bm) in enumerate(zip(blocks,Bms)):
        w,V=np.linalg.eigh(Bm)
        for k in range(len(w)):
            if w[k]<-1e-9:
                cuts.append((bi,V[:,k].copy())); added+=1
    print('  added',added,'cuts total',len(cuts),flush=True)
if best is not None:
    np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_cp_feasible_x.npy',best)
    # verify
    Bms=blockmats(best)
    print('verify block mineig',min(np.linalg.eigvalsh(B).min() for B in Bms),'eq',np.max(np.abs(E@best)),'minrho2',best[1:1+nr2].min())
else:
    print('no feasible point found in 120 iterations')
