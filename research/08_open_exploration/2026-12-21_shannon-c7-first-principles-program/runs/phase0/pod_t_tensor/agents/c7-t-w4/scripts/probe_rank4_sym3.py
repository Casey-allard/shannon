import sys
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize
from itertools import combinations_with_replacement, permutations

P = 7
MONOS = list(combinations_with_replacement(range(4), 3))
PERMS = [sorted(set(permutations(m))) for m in MONOS]
def is_clique(vals):
    s=set(vals)
    if len(s)==1: return True
    if len(s)==2:
        a,b=tuple(s); return (a-b)%P in (1,6)
    return False
NC=np.array([t for t in combinations_with_replacement(range(P),3) if not is_clique(t)])
def eval_matrix(M):
    i,j,k=NC[:,0],NC[:,1],NC[:,2]
    Mi,Mj,Mk=M[i],M[j],M[k]
    cols=[]
    for perms in PERMS:
        acc=np.zeros(len(NC))
        for (a,b,c) in perms:
            acc+=Mi[:,a]*Mj[:,b]*Mk[:,c]
        cols.append(acc)
    return np.stack(cols,axis=1)
def diag_vector(M):
    """20 x 7 matrix: column v = evaluation vector at (v,v,v) (contracts with S)."""
    D=np.zeros((len(PERMS),P))
    for v in range(P):
        for mi,perms in enumerate(PERMS):
            s=0.0
            for (a,b,c) in perms:
                s+=M[v][a]*M[v][b]*M[v][c]
            D[mi,v]=s
    return D
def objective(flatM):
    M=flatM.reshape(P,4)
    norms=np.linalg.norm(M,axis=0)
    if np.min(norms)<1e-9: return 1.0
    M=M/norms
    E=eval_matrix(M)
    s=np.linalg.svd(E,compute_uv=False)
    return float(s[-1]**2)/max(1e-30,float(np.linalg.norm(E)**2))
rng=np.random.default_rng(7)
saved=0
for trial in range(30):
    M0=rng.normal(size=(P,4))
    res=minimize(objective,M0.ravel(),method='L-BFGS-B',options={'maxiter':250,'ftol':1e-15,'gtol':1e-13})
    if res.fun<1e-14:
        M=res.x.reshape(P,4); M=M/np.linalg.norm(M,axis=0)
        E=eval_matrix(M)
        U,s,Vt=np.linalg.svd(E, full_matrices=False)
        # kernel of E in domain = rows of Vt with s approx 0
        K=Vt[s<1e-8]  # k x 20
        D=diag_vector(M)  # 20x7
        diagmat=K@D  # k x 7
        # rank of diagonal map
        print('trial',trial,'val',res.fun,'nullity',K.shape[0],'diag matrix rank',np.linalg.matrix_rank(diagmat, tol=1e-7), flush=True)
        print(' singular values of E tail', s[-5:], flush=True)
        print(' diag rows', np.round(diagmat,4), flush=True)
        np.savez(f'outputs/_probe_rank4_{saved}.npz',M=M,K=K,diagmat=diagmat)
        saved+=1
        if saved>=6: break
print('saved',saved, flush=True)
