import numpy as np, itertools, cvxpy as cp, time
t=4/7

def q_support(A):
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float); best=np.inf
    for r in range(1,n+1):
        for S in itertools.combinations(range(n),r):
            S=list(S); MS=M[np.ix_(S,S)]
            try: sol=np.linalg.solve(MS,np.ones(r))
            except np.linalg.LinAlgError: continue
            den=sol.sum()
            if abs(den)<1e-13: continue
            x=sol/den
            if np.any(x<-1e-9): continue
            best=min(best,float(x@MS@x))
    return best

def sos4_bound(A, solver=cp.CLARABEL, verbose=False, **kw):
    """max mu such that p_{M-mu J}(x)=sum_ij (M-muJ)_ij x_i^2 x_j^2 is SOS of quadratics."""
    n=A.shape[0]; M=np.eye(n)+t*A.astype(float)
    mons=[(i,j) for i in range(n) for j in range(i,n)]; md=len(mons); midx={m:k for k,m in enumerate(mons)}
    # coefficient dict for p_A: monomial sorted tuple of 4 indices (multiset)
    # p=sum_{i,j} A_ij x_i^2 x_j^2 = sum_i A_ii x_i^4 + 2 sum_{i<j} A_ij x_i^2 x_j^2
    # target coefficient (const in M, coef of mu=-1): for x_i^4: M_ii; x_i^2x_j^2: 2M_ij
    # Actually sum_{i,j} A_ij x_i^2 x_j^2: A symmetric; = sum_i A_ii x_i^4 + 2 sum_{i<j} A_ij x_i^2 x_j^2.
    # M_ij: diag 1, edge t, else 0.
    targets={}
    for i in range(n):
        targets[tuple(sorted((i,i,i,i)))]=(M[i,i],-1.0)
    for i in range(n):
        for j in range(i+1,n):
            targets[tuple(sorted((i,i,j,j)))]=(2*M[i,j],-2.0)
    Q=cp.Variable((md,md),symmetric=True); mu=cp.Variable()
    cons=[Q>>0]
    # coefficients of z^T Q z: need enforce zero for all other quartic monomials and match targets
    # enumerate all quartic monomials from pairs of basis mons
    allq={}
    for k in range(md):
        for l in range(k,md):
            q=tuple(sorted(mons[k]+mons[l]))
            allq.setdefault(q,[]).append((k,l,1.0 if k==l else 2.0))
    for q,terms in allq.items():
        # expression sum term*Q_kl
        expr=0
        for k,l,w in terms:
            expr=expr+w*Q[k,l]
        if q in targets:
            c0,c1=targets[q]
            cons.append(expr == c0 + c1*mu)
        else:
            cons.append(expr == 0)
    prob=cp.Problem(cp.Maximize(mu),cons)
    prob.solve(solver=solver, **kw)
    return float(prob.value), prob.status

if __name__=='__main__':
    def cyc(n):
        A=np.zeros((n,n),bool)
        for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
        return A
    C5=cyc(5); C7=cyc(7); Cb=~C7.copy(); np.fill_diagonal(Cb,False)
    for nm,A in [('C5',C5),('C7',C7),('Cbar7',Cb)]:
        t0=time.time()
        val,st=sos4_bound(A)
        print(nm,'q=',q_support(A),'SOS4=',val,st,'time',round(time.time()-t0,2),flush=True)
