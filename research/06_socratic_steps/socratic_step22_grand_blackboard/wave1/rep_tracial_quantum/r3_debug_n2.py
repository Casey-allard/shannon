
import numpy as np, itertools, sys, os
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
import cvxpy as cp

n=2
od=S.orbit_data(n)
blocks=S.build_blocks(n,od,verbose=False)
print('nvar',od['nvar'],'neq',len(od['eqs']),'ntri',od['ntri'],'nr2',od['nr2'])

# --- original cvxpy solve (complex A3 model) ---
V=list(itertools.product(range(7),repeat=n)); N=len(V); idx={x:i for i,x in enumerate(V)}; zero=(0,)*n
def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
A=[x for x in V if not adj(x)]; apos={x:i for i,x in enumerate(A)}; m=len(A)
rho1=cp.Variable(); rho2=cp.Variable(N); cons=[rho2[idx[zero]]==rho1]
for x in V:
    if adj(x): cons.append(rho2[idx[x]]==0)
    else:
        cons.append(rho2[idx[x]]==rho2[idx[tuple((-c)%7 for c in x)]])
        cons.append(rho2[idx[x]]>=0)
M=cp.Variable((m,m), hermitian=True); cons.append(M>>0)
for i,x in enumerate(A):
    cons.append(M[i,i]==rho2[idx[x]]); cons.append(M[apos[zero],i]==rho2[idx[x]])
for i,x in enumerate(A):
    for j,y in enumerate(A):
        d=tuple((y[k]-x[k])%7 for k in range(n))
        if adj(d): cons.append(M[i,j]==0); continue
        nx=tuple((-c)%7 for c in x)
        cons.append(M[i,j]==M[apos[d],apos[nx]])
Lrows=[[None]*(N+1) for _ in range(N+1)]; Lrows[0][0]=1-rho1
for x in V:
    e=rho1-rho2[idx[x]]; Lrows[0][1+idx[x]]=e; Lrows[1+idx[x]][0]=e
for x in V:
    for y in V:
        d=tuple((x[k]-y[k])%7 for k in range(n)); e=rho2[idx[d]]
        if x in apos and y in apos: e=e-M[apos[x],apos[y]]
        Lrows[1+idx[x]][1+idx[y]]=e
cons.append(cp.bmat(Lrows)>>0)
prob=cp.Problem(cp.Maximize(N*rho1),cons); prob.solve(solver=cp.CLARABEL)
print('orig val',prob.value,'rho1',rho1.value)
r1=float(rho1.value); r2=np.array(rho2.value).reshape(-1)
Mv=np.array(M.value).real
x=np.zeros(od['nvar']); x[0]=r1
for v in range(1,1+od['nr2']):
    dl=od['ds_of_var'][v]; d=od['V'][dl[0]]; x[v]=r2[idx[d]]
for v in range(od['ntri']):
    i=int(od['rx'][v]); j=int(od['ry'][v]); x[1+od['nr2']+v]=Mv[i,j]
print('eq residual max', np.max(np.abs(x[[e[0] for e in od['eqs']]]-x[[e[1]+0 for e in od['eqs']]])) if od['eqs'] else None)
# equality: x[v] - x[target]=0
print('eq max',max(abs(x[a]-x[b]) for a,b in od['eqs']))
# evaluate blocks
for k,bl in enumerate(blocks):
    val=bl['bconst']+bl['B']@x
    m=bl['m']; Mx=np.zeros((m,m))
    for kk,(i,j) in enumerate(S.svec_pairs(m)):
        if i==j: Mx[i,i]=val[kk]
        else: Mx[i,j]=Mx[j,i]=val[kk]/np.sqrt(2)
    ev=np.linalg.eigvalsh(Mx).min()
    print('block',k,bl['kind'],bl['lam'],'m',m,'min eig',ev)
