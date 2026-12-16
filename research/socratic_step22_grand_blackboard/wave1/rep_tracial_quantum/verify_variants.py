
import itertools, numpy as np, cvxpy as cp

def run(n=2, zero=True, cyc=True, two_psd=False, verbose=False):
    V=list(itertools.product(range(7),repeat=n)); idx={x:i for i,x in enumerate(V)}
    N=len(V); zero_=(0,)*n
    def adj(d): return d!=zero_ and all(c in (0,1,6) for c in d)
    A=[x for x in V if not adj(x)]; apos={x:i for i,x in enumerate(A)}; m=len(A)
    rho1=cp.Variable(); rho2=cp.Variable(N)
    cons=[rho2[idx[zero_]]==rho1]
    for x in V:
        if adj(x): cons.append(rho2[idx[x]]==0)
        else:
            cons.append(rho2[idx[x]]==rho2[idx[tuple((-c)%7 for c in x)]])
            cons.append(rho2[idx[x]]>=0)
    M=cp.Variable((m,m), hermitian=True); cons.append(M>>0)
    for i,x in enumerate(A):
        cons.append(M[i,i]==rho2[idx[x]]); cons.append(M[apos[zero_],i]==rho2[idx[x]])
    for i,x in enumerate(A):
        for j,y in enumerate(A):
            d=tuple((y[k]-x[k])%7 for k in range(n))
            if adj(d):
                if zero: cons.append(M[i,j]==0)
                continue
            if cyc:
                nx=tuple((-c)%7 for c in x)
                cons.append(M[i,j]==M[apos[d],apos[nx]])
    Lrows=[[None]*(N+1) for _ in range(N+1)]
    Lrows[0][0]=1-rho1
    for x in V:
        e=rho1-rho2[idx[x]]; Lrows[0][1+idx[x]]=e; Lrows[1+idx[x]][0]=e
    for x in V:
        for y in V:
            d=tuple((x[k]-y[k])%7 for k in range(n)); e=rho2[idx[d]]
            if x in apos and y in apos: e=e-M[apos[x],apos[y]]
            Lrows[1+idx[x]][1+idx[y]]=e
    cons.append(cp.bmat(Lrows)>>0)
    if two_psd:
        Grows=[[None]*(N+1) for _ in range(N+1)]; Grows[0][0]=1
        for x in V:
            Grows[0][1+idx[x]]=rho1; Grows[1+idx[x]][0]=rho1
            for y in V: Grows[1+idx[x]][1+idx[y]]=rho2[idx[tuple((x[k]-y[k])%7 for k in range(n))]]
        cons.append(cp.bmat(Grows)>>0)
    p=cp.Problem(cp.Maximize(N*rho1),cons); p.solve(solver=cp.CLARABEL, verbose=False)
    im=float(np.max(np.abs(np.imag(M.value)))) if M.value is not None else None
    return p.value, p.status, im

for name,kw in [("base",{}),("nozero",dict(zero=False)),("noccyc",dict(cyc=False)),("2psd",dict(two_psd=True)),("nozero_nocyc",dict(zero=False,cyc=False))]:
    try: print(name, run(**kw), flush=True)
    except Exception as e: print(name,'ERR',e, flush=True)
