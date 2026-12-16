
# Reconstruct the Stage-29 Tracial_NC degree-3 tracial SDP and check n=1,2 values.
import itertools, numpy as np, cvxpy as cp, json, sys

def make_graph(n):
    V = list(itertools.product(range(7), repeat=n))
    idx = {x:i for i,x in enumerate(V)}
    def adj(d):
        return d != (0,)*n and all(c in (0,1,6) for c in d)
    return V, idx, adj

def solve(n, add_M_nonneg=False, add_2pt_psd=False, verbose=True):
    V, idx, adj = make_graph(n)
    N = len(V)
    zero = (0,)*n
    A = [x for x in V if not adj(x)]
    apos = {x:i for i,x in enumerate(A)}
    m = len(A)
    rho1 = cp.Variable()
    # rho2 variables for all d in V: use full array via a variable per d, but tie rho2[-x]=rho2[x]
    rho2 = cp.Variable(N)
    cons = [rho2[idx[zero]] == rho1]
    for x in V:
        if adj(x):
            cons.append(rho2[idx[x]] == 0)
        else:
            cons.append(rho2[idx[x]] == rho2[idx[tuple((-c)%7 for c in x)]])
            cons.append(rho2[idx[x]] >= 0)
    M = cp.Variable((m,m), symmetric=True)
    cons.append(M >> 0)
    # rows for x in A: M indexed by A; fill all N x N matrix Mfull in cvxpy expr
    # Build index mapping for pairs: represent Mfull as expression via a dict.
    # constraints: diagonal, row0
    for i,x in enumerate(A):
        cons.append(M[i,i] == rho2[idx[x]])
        cons.append(M[apos[zero], i] == rho2[idx[x]])
    # cyclic relations and zero constraints
    for i,x in enumerate(A):
        for j,y in enumerate(A):
            d = tuple((y[k]-x[k])%7 for k in range(n))
            if adj(d):
                cons.append(M[i,j] == 0)
                continue
            # if d in A: cyclic M(x,y) = M(d, -x)
            nx = tuple((-c)%7 for c in x)
            cons.append(M[i,j] == M[apos[d], apos[nx]])
            # symmetry gives also other permutations
    # border matrix L (size 1+N)
    # entries: use expressions; use a list of rows construction via cp.bmat
    blocks = []
    # construct L as a cp expression by summing: easier use loop assign to a cp Variable symmetric? Use cp.bmat
    # We will build L with cvxpy expressions in a list-of-lists (N+1)^2 -> ok for n<=2 (50x50)
    Lrows = [[None]*(N+1) for _ in range(N+1)]
    Lrows[0][0] = 1 - rho1
    for x in V:
        e = rho1 - rho2[idx[x]]
        Lrows[0][1+idx[x]] = e
        Lrows[1+idx[x]][0] = e
    for x in V:
        for y in V:
            d = tuple((x[k]-y[k])%7 for k in range(n))
            e = rho2[idx[d]]
            if x in apos and y in apos:
                e = e - M[apos[x], apos[y]]
            Lrows[1+idx[x]][1+idx[y]] = e
    L = cp.bmat(Lrows)
    cons.append(L >> 0)
    if add_2pt_psd:
        # Gamma = [[1, rho1*1^T],[rho1*1, R2]]
        Grows=[[None]*(N+1) for _ in range(N+1)]
        Grows[0][0]=1
        for x in V:
            Grows[0][1+idx[x]]=rho1; Grows[1+idx[x]][0]=rho1
            for y in V:
                Grows[1+idx[x]][1+idx[y]]=rho2[idx[tuple((x[k]-y[k])%7 for k in range(n))]]
        cons.append(cp.bmat(Grows) >> 0)
    if add_M_nonneg:
        cons.append(M >= 0)
    prob = cp.Problem(cp.Maximize(N*rho1), cons)
    prob.solve(solver=cp.CLARABEL, verbose=verbose)
    return dict(n=n, status=prob.status, val=float(prob.value) if prob.value is not None else None,
                rho1=float(rho1.value) if rho1.value is not None else None)

if __name__ == '__main__':
    for n in [1,2]:
        for flags in [dict(add_M_nonneg=False), dict(add_M_nonneg=True)]:
            try:
                r = solve(n, verbose=False, **flags)
                print(r, flags, flush=True)
            except Exception as ex:
                print('ERR', n, flags, repr(ex), flush=True)
