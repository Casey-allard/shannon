
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from scipy import sparse

n=2
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
isoX,_=S.load_iso(n,'X0')
V=od['V']; N=len(V); zero=(0,)*n; idx={x:i for i,x in enumerate(V)}
def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
# reconstruct x from prior debug: rerun simpler: use saved? recompute quickly from earlier? Let's just recompute by reading? 
# Instead: load x from a saved npz if exists? not saved. Redo cvxpy? expensive ~40s. Let's save in debug script earlier: not.
# We'll recompute L only if we have rho arrays; let's redo the cvxpy solve quickly.
import cvxpy as cp
A=[x for x in V if not adj(x)]; apos={x:i for i,x in enumerate(A)}; m=len(A)
rho1=cp.Variable(); rho2=cp.Variable(N); cons=[rho2[idx[zero]]==rho1]
for x in V:
    if adj(x): cons.append(rho2[idx[x]]==0)
    else:
        cons.append(rho2[idx[x]]==rho2[idx[tuple((-c)%7 for c in x)]]); cons.append(rho2[idx[x]]>=0)
M=cp.Variable((m,m), hermitian=True); cons.append(M>>0)
for i,x in enumerate(A):
    cons.append(M[i,i]==rho2[idx[x]]); cons.append(M[apos[zero],i]==rho2[idx[x]])
for i,x in enumerate(A):
    for j,y in enumerate(A):
        d=tuple((y[k]-x[k])%7 for k in range(n))
        if adj(d): cons.append(M[i,j]==0); continue
        nx=tuple((-c)%7 for c in x); cons.append(M[i,j]==M[apos[d],apos[nx]])
N0=N+1
L=cp.Variable((N0,N0), symmetric=True)
cons2=[L[0,0]==1-rho1]
for x in V:
    e=rho1-rho2[idx[x]]; cons2.append(L[0,1+idx[x]]==e); cons2.append(L[1+idx[x],0]==e)
for x in V:
    for y in V:
        d=tuple((x[k]-y[k])%7 for k in range(n)); e=rho2[idx[d]]
        if x in apos and y in apos: e=e-M[apos[x],apos[y]]
        cons2.append(L[1+idx[x],1+idx[y]]==e)
cons2.append(L>>0)
prob=cp.Problem(cp.Maximize(N*rho1),cons+cons2); prob.solve(solver=cp.CLARABEL)
print('val',prob.value)
Mv=np.array(M.value).real; Lv=np.array(L.value).real
rho2v=np.array(rho2.value)
# build x
x=np.zeros(od['nvar']); x[0]=float(rho1.value)
for v in range(1,1+od['nr2']):
    dl=od['ds_of_var'][v]; x[v]=rho2v[idx[od['V'][dl[0]]]]
for v in range(od['ntri']):
    x[1+od['nr2']+v]=Mv[int(od['rx'][v]),int(od['ry'][v])]
# Compare for lam=3
for lam,(d,mm,E) in isoX.items():
    bl=[b for b in blocks if b['kind']=='L' and b['lam']==lam][0]
    val=bl['bconst']+bl['B']@x
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(S.svec_pairs(mm)):
        if i==j: Bm[i,i]=val[kk]
        else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
    direct=E.T@Lv@E
    print('lam',lam,'m',mm,'diff norm',np.linalg.norm(Bm-direct), 'direct mineig',np.linalg.eigvalsh(direct).min(),'mineig block',np.linalg.eigvalsh(Bm).min())
