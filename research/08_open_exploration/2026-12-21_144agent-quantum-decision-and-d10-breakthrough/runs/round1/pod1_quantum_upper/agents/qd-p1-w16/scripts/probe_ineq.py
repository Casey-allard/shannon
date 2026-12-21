import numpy as np, scipy.sparse as sp
from fractions import Fraction
from scipy.optimize import linprog
import os
PRIOR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..','..','..','..','..','..','..','2026-12-21_144agent-lower-and-quantum-breakthrough','runs','round2','pod4_upper_round2','agents','lq-p4u-w06','outputs','sdp_export'))
d=os.path.join(PRIOR,'m11')
def load(f):
    z=np.load(f,allow_pickle=True)
    return sp.csc_matrix((z['data'],z['indices'],z['indptr']),shape=tuple(z['shape']))
Ai=load(os.path.join(d,'A_ineq.npz')); Ai.eliminate_zeros()
b=np.load(os.path.join(d,'b_ineq.npy'))
D=Ai.toarray()
print('shape',D.shape,'support cols',sorted(set(np.nonzero(D)[1].tolist())))
# exact rank via Fraction Gaussian elimination on rows
def rank_fraction(M):
    M=[[Fraction(int(v)) for v in row] for row in M]
    m=len(M); n=len(M[0]); r=0; piv=[]
    for c in range(n):
        p=None
        for i in range(r,m):
            if M[i][c]!=0: p=i; break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        pv=M[r][c]
        M[r]=[x/pv for x in M[r]]
        for i in range(m):
            if i!=r and M[i][c]!=0:
                f=M[i][c]
                M[i]=[a-f*bb for a,bb in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==m: break
    return r,piv
r,piv=rank_fraction(D.tolist())
print('rank over Q',r,'pivot cols',piv)
# find independent row basis greedily over Q on nonzero columns only
cols=sorted(set(np.nonzero(D)[1].tolist()))
Ds=D[:,cols]; bs=b
def rank_rows(rows):
    if not rows: return 0
    return rank_fraction([Ds[i].tolist() for i in rows])[0]
basis=[]; deps=[]
for i in range(D.shape[0]):
    if rank_rows(basis+[i])>len(basis): basis.append(i)
    else: deps.append(i)
print('basis rows',basis,'rank',len(basis))
print('dependent rows',deps,'count',len(deps))
# For each row i, check if implied by others: exists c>=0: sum_{j!=i} c_j a_j = a_i, sum c_j b_j <= b_i
# lp minimize sum c_j s.t. sum c_j a_j = a_i, c>=0, with slack s>=0: sum c_j b_j + s = b_i (s>=0)
for i in range(D.shape[0]):
    others=[j for j in range(D.shape[0]) if j!=i]
    # variables c_j (44-1) and s
    Aeq=np.hstack([Ds[others].T, np.zeros((len(cols),1))])
    beq=Ds[i]
    bub=np.concatenate([bs[others],[1.0]])
    Aub=np.zeros((1,len(others)+1)); Aub[0,:len(others)]=bs[others]; Aub[0,-1]=1.0
    bub2=np.array([bs[i]])
    c=np.zeros(len(others)+1); c[-1]=1.0
    res=linprog(c,A_ub=Aub,b_ub=bub2,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*len(others)+[(0,None)],method='highs')
    implied = res.success and res.fun<=1e-9
    if implied:
        nz=[(others[k],round(float(res.x[k]),6)) for k in range(len(others)) if res.x[k]>1e-9]
        print(f'row {i}: IMPLIED (slack {float(res.x[-1]):.3g}) using {nz}')
    else:
        print(f'row {i}: NOT implied (success={res.success}, fun={res.fun if res.success else None})')
