import numpy as np, itertools
import w3_mixed as wm
def exact_min(M):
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
for (d,k) in [(1,0),(1,1)]:
    N=7**d; cols=[]
    for i in range(N):
        x=np.zeros(N); x[i]=1; cols.append(wm.apply_mixed(x.reshape((7,)*d),d,k).reshape(-1))
    M=np.stack(cols,1)
    E,arg=exact_min(M)
    print('exact d,k',d,k,'min E',E,'psi',1/E,'arg',arg)
