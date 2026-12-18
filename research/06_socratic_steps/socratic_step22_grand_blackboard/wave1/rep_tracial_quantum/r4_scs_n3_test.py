
import numpy as np, sys, time
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
import scipy.sparse as sp, scs

def scs_order_perm(m):
    # our pairs: for j in range(m): for i<=j: (i,j)   [col-major upper]
    # scs/cvxpy: for i in range(m): for j in range(i,m): (i,j)  [row-major upper]
    ours=[]; 
    for j in range(m):
        for i in range(j+1): ours.append((i,j))
    sc=[]; 
    for i in range(m):
        for j in range(i,m): sc.append((i,j))
    pos={p:k for k,p in enumerate(ours)}
    return np.array([pos[p] for p in sc])

def to_scs(Ablocks, blocks, nvar):
    # Ablocks: list of (ms, nvar) in our svec order; return stacked rows in scs order
    rows=[]
    for A,bl in zip(Ablocks,blocks):
        p=scs_order_perm(bl['m']); rows.append(A[p])
    return np.vstack(rows)

n=3
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; ne=len(od['eqs']); nr2=od['nr2']
# our A rows: equality, nonneg, blocks
E=np.zeros((ne,nt))
for k,(v,t) in enumerate(od['eqs']): E[k,v]+=1; E[k,t]-=1
Nn=np.zeros((nr2,nt)); Nn[np.arange(nr2),1+np.arange(nr2)]=-1.0
Bmat=np.vstack([-bl['B'] for bl in blocks])
Bmat_scs=to_scs([-bl["B"] for bl in blocks], blocks, nt)
bconst_scs=np.concatenate([bl['bconst'][scs_order_perm(bl['m'])] for bl in blocks])
b=np.concatenate([np.zeros(ne),np.zeros(nr2),bconst_scs])
A_all=np.vstack([E,Nn,Bmat_scs])
print('A shape',A_all.shape,'nnz',np.count_nonzero(A_all))
q=np.zeros(nt); q[0]=-float(7**n)
data={'A':sp.csc_matrix(A_all),'b':b,'c':q}
cone={'z':ne,'l':nr2,'s':[bl['m'] for bl in blocks]}
t0=time.time()
sol=scs.solve(data,cone,verbose=False,eps_abs=1e-5,eps_rel=1e-5,max_iters=20000)
print('time %.1f'%(time.time()-t0),'status',sol['info']['status'],'pobj',sol['info'].get('pobj'), 'val', 7**n*sol['x'][0])
print('iter',sol['info'].get('iter'))
