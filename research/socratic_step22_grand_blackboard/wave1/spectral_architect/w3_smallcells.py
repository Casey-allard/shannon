import numpy as np, itertools, math
import w3_mixed as wm
def simplex_min_dense(M):
    N=M.shape[0]; best=1e9; arg=None
    for r in range(1,N+1):
        for S in itertools.combinations(range(N),r):
            S=list(S); A=M[np.ix_(S,S)]
            try: w=np.linalg.solve(A,np.ones(r))
            except np.linalg.LinAlgError: continue
            if w.min()<=0: continue
            E=1.0/w.sum()
            if E<best: best=E; arg=S
    return best,arg
for d,k in [(1,0),(1,1),(2,0),(2,2),(3,3)]:
    # build dense M via apply to basis (small)
    N=7**d; cols=[]
    for i in range(N):
        x=np.zeros(N); x[i]=1; cols.append(wm.apply_mixed(x.reshape((7,)*d),d,k).reshape(-1))
    M=np.stack(cols,1)
    E,arg=simplex_min_dense(M)
    print(d,k,'psi=%.9f'%(1/E),'root=%.9f'%((1/E)**(1/d)),'argsize',len(arg) if arg else None)
