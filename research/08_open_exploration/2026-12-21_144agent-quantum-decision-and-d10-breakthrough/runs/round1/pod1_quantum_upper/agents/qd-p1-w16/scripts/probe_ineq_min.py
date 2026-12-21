import numpy as np, scipy.sparse as sp, os
from scipy.optimize import linprog
PRIOR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..','..','..','..','..','..','..','2026-12-21_144agent-lower-and-quantum-breakthrough','runs','round2','pod4_upper_round2','agents','lq-p4u-w06','outputs','sdp_export','m11'))
def load(f):
    z=np.load(f,allow_pickle=True)
    return csc(z)
def csc(z): return sp.csc_matrix((z['data'],z['indices'],z['indptr']),shape=tuple(z['shape']))
Ai=load(os.path.join(PRIOR,'A_ineq.npz')); Ai.eliminate_zeros(); Di=Ai.toarray(); bi=np.load(os.path.join(PRIOR,'b_ineq.npy'))
Ae=load(os.path.join(PRIOR,'A_eq.npz')); Ae.eliminate_zeros(); De=Ae.toarray()
allD=np.vstack([Di,De]); cols=np.nonzero(np.any(allD!=0,axis=0))[0]
Di=Di[:,cols]; De=De[:,cols]
essential=[1,2,6,10,14,15,18,19,22,26,27,30,31,34,35,38,39,42,43]
rest=[i for i in range(44) if i not in essential]
print('essential',len(essential),'rest',len(rest))
# test each rest implied by essential + eq
for i in rest:
    n=len(essential)+De.shape[0]+1
    Aeq=np.zeros((Di.shape[1],n))
    Aeq[:,:len(essential)]=Di[essential].T
    Aeq[:,len(essential):len(essential)+De.shape[0]]=De.T
    beq=Di[i]
    Aub=np.zeros((1,n)); Aub[0,:len(essential)]=bi[essential]; Aub[0,-1]=1.0
    c=np.zeros(n); c[-1]=1.0
    bounds=[(0,None)]*len(essential)+[(None,None)]*De.shape[0]+[(0,None)]
    r=linprog(c,A_ub=Aub,b_ub=np.array([bi[i]]),A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
    ok=r.success and r.fun<=1e-9
    # get witness sparsity
    if ok:
        nz=[(essential[k],round(float(r.x[k]),4)) for k in range(len(essential)) if r.x[k]>1e-8]
        nze=[(k,round(float(r.x[len(essential)+k]),4)) for k in range(De.shape[0]) if abs(r.x[len(essential)+k])>1e-8]
        print(i,'implied by essential; ineq',nz,'eq',nze)
    else:
        print(i,'NOT implied by essential; success',r.success,'fun',r.fun if r.success else None)
