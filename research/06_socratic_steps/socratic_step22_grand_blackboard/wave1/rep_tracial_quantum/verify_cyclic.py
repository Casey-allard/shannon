
# Tracial_NC, complex Hermitian A3-only formulation: verify n=1,2 against Stage29 values.
import itertools, numpy as np, cvxpy as cp

def solve_cyclic(n, add_M_nonneg=False, verbose=False):
    V = list(itertools.product(range(7), repeat=n))
    idx = {x:i for i,x in enumerate(V)}
    N=len(V); zero=(0,)*n
    def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
    A=[x for x in V if not adj(x)]
    apos={x:i for i,x in enumerate(A)}; m=len(A)
    rho1=cp.Variable()
    rho2=cp.Variable(N)
    cons=[rho2[idx[zero]]==rho1]
    for x in V:
        if adj(x): cons.append(rho2[idx[x]]==0)
        else:
            cons.append(rho2[idx[x]]==rho2[idx[tuple((-c)%7 for c in x)]])
            cons.append(rho2[idx[x]]>=0)
    M=cp.Variable((m,m), hermitian=True)
    cons.append(M >> 0)
    for i,x in enumerate(A):
        cons.append(M[i,i]==rho2[idx[x]])
        cons.append(M[apos[zero],i]==rho2[idx[x]])
    # cyclic: M(x,y) = M(y-x, -x); zero when x~y (difference adjacent)
    for i,x in enumerate(A):
        for j,y in enumerate(A):
            d=tuple((y[k]-x[k])%7 for k in range(n))
            if adj(d):
                cons.append(M[i,j]==0); continue
            nx=tuple((-c)%7 for c in x)
            cons.append(M[i,j]==M[apos[d],apos[nx]])
    # border
    Lrows=[[None]*(N+1) for _ in range(N+1)]
    Lrows[0][0]=1-rho1
    for x in V:
        e=rho1-rho2[idx[x]]; Lrows[0][1+idx[x]]=e; Lrows[1+idx[x]][0]=e
    for x in V:
        for y in V:
            d=tuple((x[k]-y[k])%7 for k in range(n))
            e=rho2[idx[d]]
            if x in apos and y in apos: e=e-M[apos[x],apos[y]]
            Lrows[1+idx[x]][1+idx[y]]=e
    cons.append(cp.bmat(Lrows) >> 0)
    if add_M_nonneg: cons.append(cp.real(M)>=0)  # not the right thing for complex; skip
    prob=cp.Problem(cp.Maximize(N*rho1), cons)
    prob.solve(solver=cp.CLARABEL, verbose=verbose)
    return prob.value, prob.status

for n in [1,2]:
    v,st=solve_cyclic(n)
    print(n, v, st, flush=True)
