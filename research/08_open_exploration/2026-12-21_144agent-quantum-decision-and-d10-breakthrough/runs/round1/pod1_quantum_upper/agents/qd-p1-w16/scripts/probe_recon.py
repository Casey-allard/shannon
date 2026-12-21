import numpy as np, scipy.sparse as sp, json, os
from fractions import Fraction
R = os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..','..','..','..','..','..'))
PRIOR = os.path.join(R,'2026-12-21_144agent-lower-and-quantum-breakthrough','runs','round2','pod4_upper_round2','agents','lq-p4u-w06','outputs','sdp_export','m11')
OUT = os.path.abspath(os.path.join(os.path.dirname(__file__),'..','outputs')); PARENT=os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..','qd-pod1','outputs'))
A=sp.load_npz(os.path.join(PARENT,'Ared.npz')).tocsc()
Aord=sp.load_npz(os.path.join(PARENT,'Aord_clean.npz')).tocsc()
q=np.load(os.path.join(PARENT,'q.npy')); qred=np.load(os.path.join(PARENT,'qred.npy'))
b=np.load(os.path.join(PARENT,'bord.npy'))
rm=np.load(os.path.join(PARENT,'reduction_map.npz'))
T=sp.csc_matrix((rm['T_data'],rm['T_indices'],rm['T_indptr']),shape=tuple(rm['T_shape']))
free=rm['free_cols']; piv=rm['pivot_cols']; zero=rm['zero_cols']
print('partition ok', len(free)+len(piv)+len(zero)==4957, len(set(free)|set(piv)|set(zero))==4957)
# 1. T structure
Tc=T.tocsr()
rows_free=[int(x) for x in free]
# T[free_i, i] == 1 ?
sub=T[free,:].tocsr()
print('T free block identity:', (sub - sp.identity(len(free),format='csr')).nnz)
print('T zero rows all zero:', T[zero,:].nnz, 'expected 0; T rows zero all?', T[zero,:].nnz)
# 2. Ared == Aord@T
D=(Aord@T - A).tocsc(); D.eliminate_zeros(); print('Aord@T - Ared nnz',D.nnz,'maxabs',abs(D).max() if D.nnz else 0)
# 3. qred == T.T q
qr=T.T@q; print('qred diff', np.max(np.abs(qr-qred)))
# 4. independent RREF from prior A_eq
z=np.load(os.path.join(PRIOR,'A_eq.npz'),allow_pickle=True)
Aeq=sp.csc_matrix((z['data'],z['indices'],z['indptr']),shape=tuple(z['shape'])); Aeq.eliminate_zeros()
cols=np.flatnonzero(np.any(Aeq.toarray()!=0,axis=0)); print('Aeq support cols',len(cols),cols.min(),cols.max())
M=Aeq[:,cols].toarray()
# rational RREF
def rref(M):
    A=[[Fraction(int(round(v))) for v in row] for row in M]; m=len(A); n=len(A[0]); r=0; piv=[]
    for c in range(n):
        p=None
        for i in range(r,m):
            if A[i][c]!=0: p=i; break
        if p is None: continue
        A[r],A[p]=A[p],A[r]
        pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]!=0:
                f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        piv.append(int(cols[c])); r+=1
        if r==m: break
    return A[:r],piv
Rr,pp=rref(M); print('independent RREF rank',len(pp),'piv cols',pp)
print('T pivots match RREF:', [int(x) for x in piv]==pp)
# compare pivot relation: T[pivot_row, free_col] should equal -Rrrow[pivot,j] for old free j
def frac_coef(rr,i,j):
    # rr row i, global old col j; if j in cols map
    pos={int(c):k for k,c in enumerate(cols)}
    if j not in pos: return Fraction(0)
    return rr[i][pos[j]]
# build dict from T pivot rows
Tc=T.tocsc(); ok=True; maxdiff=0; bad=0
# T pivot rows: iterate columns
Tcsr=T.tocsr()
for ri,gp in enumerate(pp):
    row=Tcsr.getrow(int(piv[ri]) if int(piv[ri])==gp else int(piv[ri]))
    # locate row by global col gp in piv
    idx=[k for k,x in enumerate(piv) if int(x)==gp][0]
    row=Tcsr.getrow(int(piv[idx])).tocoo()
    d={int(j):float(v) for j,v in zip(row.col,row.data) if int(j)<392}
    for j in cols:
        j=int(j)
        if j in zero: continue
        expect=float(-rrcoef) if False else None
    # compare via direct formula
    for j in range(392):
        if j in set(int(x) for x in zero): continue
        c=row_d.get(j,0.0) if False else None
    # simply compare non-default entries
    for j,v in d.items():
        if j in set(int(x) for x in zero): continue
        # find free index of old j
        fidx=np.flatnonzero(free==j)
        if len(fidx)==0: exp=0.0
        else:
            val=Tcsr[int(piv[idx]),int(fidx[0])]
            # coefficient = - RREF[pivotrow, jpos]
            pass
print('checking pivot relation numerically via reconstruction of RREF rows saved?')
npz=os.path.join(R,'2026-12-21_144agent-lower-and-quantum-breakthrough','runs','round1','pod4_quantum_alpha','upper','agents','lq-p4u-w06','outputs','sdp_export','m11')
