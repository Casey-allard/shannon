"""Brute-force (no symmetry) Lasserre level-2 for d=1 C7, for validation."""
import itertools, json, sys, time
import numpy as np
import cvxpy as cp

def main():
    d=1; N=7
    coords=list(itertools.product(range(7),repeat=d))
    def idx(c): return c[0]
    def adj(u,v):
        df=[(a-b)%7 for a,b in zip(coords[u],coords[v])]
        return any(df) and all(x in (0,1,6) for x in df)
    A=np.array([[adj(u,v) for v in range(N)] for u in range(N)])
    # independent subsets sizes 1..4
    indep=[]
    for m in range(1,5):
        for S in itertools.combinations(range(N),m):
            if all(not A[u,v] for u,v in itertools.combinations(S,2)):
                indep.append(tuple(S))
    singles=[S for S in indep if len(S)==1]
    pairs=[S for S in indep if len(S)==2]
    rows=[()] + singles + pairs
    pos={S:i for i,S in enumerate(rows)}
    var_index={S:i for i,S in enumerate(indep)}
    nv=len(indep)
    y=cp.Variable(nv)
    n=len(rows)
    # build affine matrix M with entry sum coeff*y + const
    entries=[]; 
    # represent M as list of dense coeff matrices per variable plus constant
    Mconst=np.zeros((n,n)); Mc=[np.zeros((n,n)) for _ in range(nv)]
    for i,S in enumerate(rows):
        for j,T in enumerate(rows):
            U=tuple(sorted(set(S)|set(T)))
            if len(U)>4: continue
            if any(A[u,v] for u,v in itertools.combinations(U,2)):
                continue
            if len(U)==0:
                Mconst[i,j]=1.0
            else:
                Mc[var_index[U]][i,j]+=1.0
    M=cp.Constant(Mconst)
    for vi in range(nv):
        M=M+cp.Constant(Mc[vi])*y[vi]
    obj=cp.sum([y[var_index[(i,)]] for i in range(N)])
    prob=cp.Problem(cp.Maximize(obj),[M>>0])
    t=time.time(); prob.solve(solver='CLARABEL')
    print('status',prob.status,'value',prob.value,'theta',7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)),'time',time.time()-t)
    yv=np.array(y.value)
    print('singles',yv[[var_index[(i,)] for i in range(N)]])
    print('pairs',{S:round(float(yv[var_index[S]]),6) for S in pairs})
    print('triples',{S:round(float(yv[var_index[S]]),6) for S in indep if len(S)==3})
    Mv=M.value
    print('min_eig_M',np.linalg.eigvalsh(Mv).min())
    json.dump({'status':str(prob.status),'value':float(prob.value),'min_eig':float(np.linalg.eigvalsh(Mv).min())},open('outputs/d1_direct_dense.json','w'),indent=1)

if __name__=='__main__': main()
