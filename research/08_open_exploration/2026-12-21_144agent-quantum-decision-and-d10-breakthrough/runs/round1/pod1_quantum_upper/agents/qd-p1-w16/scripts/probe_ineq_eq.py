import numpy as np, scipy.sparse as sp, os
from scipy.optimize import linprog
PRIOR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..','..','..','..','..','..','..','2026-12-21_144agent-lower-and-quantum-breakthrough','runs','round2','pod4_upper_round2','agents','lq-p4u-w06','outputs','sdp_export','m11'))
def load(f):
    z=np.load(f,allow_pickle=True)
    return sp.csc_matrix((z['data'],z['indices'],z['indptr']),shape=tuple(z['shape']))
Ai=load(os.path.join(PRIOR,'A_ineq.npz')); Ai.eliminate_zeros(); Di=Ai.toarray(); bi=np.load(os.path.join(PRIOR,'b_ineq.npy'))
Ae=load(os.path.join(PRIOR,'A_eq.npz')); Ae.eliminate_zeros(); De=Ae.toarray(); be=np.load(os.path.join(PRIOR,'b_eq.npy'))
print('ineq true nnz',Ai.nnz,'eq true nnz',Ae.nnz)
print('eq true nonzero rows', int(np.sum(np.any(De!=0,axis=1))),'of',De.shape[0], 'zero rows', int(np.sum(~np.any(De!=0,axis=1))))
# extract nonzero columns universe
allD=np.vstack([Di,De]); cols=np.nonzero(np.any(allD!=0,axis=0))[0]
Di=Di[:,cols]; De=De[:,cols]
# redundant test modulo equalities: vars c (43) >=0, d (53) free, s>=0
n_i=Di.shape[0]; n_e=De.shape[0]
res_imp=[]
for i in range(n_i):
    others=[j for j in range(n_i) if j!=i]
    n=len(others)+n_e+1
    Aeq=np.zeros((Di.shape[1],n))
    Aeq[:,:len(others)]=Di[others].T
    Aeq[:,len(others):len(others)+n_e]=De.T
    Aeq[:, -1:]=0
    beq=Di[i]
    # slack: sum c_j bi_j + s = bi_i
    Aub=np.zeros((1,n)); Aub[0,:len(others)]=bi[others]; Aub[0,-1]=1.0
    c=np.zeros(n); c[-1]=1.0
    bounds=[(0,None)]*len(others)+[(None,None)]*n_e+[(0,None)]
    r=linprog(c,A_ub=Aub,b_ub=np.array([bi[i]]),A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
    if r.success and r.fun<=1e-9:
        res_imp.append(i)
        nz=[(others[k],round(float(r.x[k]),4)) for k in range(len(others)) if r.x[k]>1e-8]
        nze=[(k,round(float(r.x[len(others)+k]),4)) for k in range(n_e) if abs(r.x[len(others)+k])>1e-8]
        print(f'row {i}: IMPLIED with ineq_comb {nz} eq_terms {len(nze)}')
    else:
        print(f'row {i}: essential (lp success={r.success})')
print('implied count',len(res_imp),res_imp)
