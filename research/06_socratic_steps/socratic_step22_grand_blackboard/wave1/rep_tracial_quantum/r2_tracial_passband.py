
# Round-2 fusion: tracial n=2 optimum vs the pass-band identity of geometry_fourier (H22-006).
import itertools, numpy as np, cvxpy as cp, math, json

TH=3.3176672073940954

def solve_cyclic(n):
    V=list(itertools.product(range(7),repeat=n)); N=len(V); idx={x:i for i,x in enumerate(V)}
    zero=(0,)*n
    def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
    A=[x for x in V if not adj(x)]; apos={x:i for i,x in enumerate(A)}; m=len(A)
    rho1=cp.Variable(); rho2=cp.Variable(N)
    cons=[rho2[idx[zero]]==rho1]
    for x in V:
        if adj(x): cons.append(rho2[idx[x]]==0)
        else:
            cons.append(rho2[idx[x]]==rho2[idx[tuple((-c)%7 for c in x)]])
            cons.append(rho2[idx[x]]>=0)
    M=cp.Variable((m,m), hermitian=True); cons.append(M>>0)
    for i,x in enumerate(A):
        cons.append(M[i,i]==rho2[idx[x]]); cons.append(M[apos[zero],i]==rho2[idx[x]])
    for i,x in enumerate(A):
        for j,y in enumerate(A):
            d=tuple((y[k]-x[k])%7 for k in range(n))
            if adj(d): cons.append(M[i,j]==0); continue
            nx=tuple((-c)%7 for c in x)
            cons.append(M[i,j]==M[apos[d],apos[nx]])
    Lrows=[[None]*(N+1) for _ in range(N+1)]; Lrows[0][0]=1-rho1
    for x in V:
        e=rho1-rho2[idx[x]]; Lrows[0][1+idx[x]]=e; Lrows[1+idx[x]][0]=e
    for x in V:
        for y in V:
            d=tuple((x[k]-y[k])%7 for k in range(n)); e=rho2[idx[d]]
            if x in apos and y in apos: e=e-M[apos[x],apos[y]]
            Lrows[1+idx[x]][1+idx[y]]=e
    cons.append(cp.bmat(Lrows)>>0)
    prob=cp.Problem(cp.Maximize(N*rho1),cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value), np.array(rho2.value).reshape((7,)*n), float(rho1.value), prob.status

def hhat_factory(n):
    lam=np.array([2*np.cos(2*np.pi*k/7) for k in range(7)])
    hh=(1-lam/lam.min())
    out=hh.copy()
    for ax in range(n-1):
        out=np.multiply.outer(out,hh)
    return out

for n in [1,2]:
    val,rho2,rho1,st=solve_cyclic(n)
    print("n",n,"value",val,"status",st,"rho1",rho1)
    H=hhat_factory(n)
    rhat=np.fft.fftn(rho2)  # sum_d rho2[d] e^{-2pi i xi.d/7}
    # check identity: sum_xi H(xi) rhat(xi) = 7^n rho1
    idr=np.sum(H*rhat)
    print(" identity sum H rhat =",idr.real," 7^n rho1 =",7**n*rho1," imag",abs(idr.imag))
    # pass band: all coords in {0,1,2,5,6}
    pb=np.array([all(c in (0,1,2,5,6) for c in xi) for xi in itertools.product(range(7),repeat=n)])
    Ppass_tr=(np.sum(rhat.reshape(-1)[pb])/(7**n*rho1)).real
    print(" P_pass^tr =",Ppass_tr," threshold (theta/7)^n=",(TH/7)**n, " ratio",Ppass_tr/(TH/7)**n)
    print(" min Re rhat on passband:",np.min(rhat.reshape(-1)[pb].real), " sum negative real part:", np.sum(np.minimum(rhat.reshape(-1)[pb].real,0)))
    print(" total sum over all xi rhat:",np.sum(rhat).real," (should be 7^n rho1 =",7**n*rho1,")")
    # also classical LP max inner distribution P_pass for comparison
    np.save("/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r2_tracial_rho2_n%d.npy"%n, rho2)
