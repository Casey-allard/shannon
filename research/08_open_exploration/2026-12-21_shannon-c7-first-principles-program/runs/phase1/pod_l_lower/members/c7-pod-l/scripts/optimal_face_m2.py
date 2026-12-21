"""Test whether the optimal primal face of C7^box2 contains a matrix that is
block-constant on {v,u}x{v,u} for a separated pair {v,u} (single-merge equality)."""
import sys, numpy as np, cvxpy as cp, warnings, time
sys.path.insert(0,'scripts')
theta=3.3176672073940954
V=[(a,b) for a in range(7) for b in range(7)]
def rel(x,y): return all((a-b)%7 in (0,1,6) for a,b in zip(x,y))
def build_M2():
    y=(7-theta)/2
    M=np.zeros((49,49))
    for a in range(49):
        for b in range(49):
            if a==b: M[a,b]=theta**2-1.0
            else:
                d=[V[a][k]-V[b][k] for k in range(2)]
                # reduce mod 7 to {-3..3}
                d=[(t+3)%7-3 for t in d]
                if any(t not in (-1,0,1) for t in d): M[a,b]=-1.0
                else:
                    sup=sum(1 for t in d if t!=0)
                    M[a,b]=-1.0+theta**(2-sup)*y**sup
    return M
M2=build_M2()
ev,U=np.linalg.eigh(M2)
print("M2 min eig",ev.min(),"num zero-ish",int((abs(ev)<1e-8).sum()))
sel=ev> -1e-8  # keep kernel incl small numerical zero
# better: kernel = eigenvalues within 1e-7 of 0
K=np.where(np.abs(ev)<1e-7)[0]
Un=U[:,K]; print("kernel dim",Un.shape[1],"eigen value range in K",ev[K].min(),ev[K].max(),"min positive eig",ev[ev>1e-7].min())
# C (d x d) PSD trace1; Z=Un C Un^T
d=Un.shape[1]
pairs=[(0,2),(0,3),(0,4)]  # some separated pairs (verify)
pairs=[p for p in pairs if not rel(V[p[0]],V[p[1]])]
for pair in pairs:
    v,u=pair
    C=cp.Variable((d,d),symmetric=True)
    Z=Un@C@Un.T
    cons=[C>>0, cp.trace(C)==1]
    # all ambient edge zeros
    for a in range(49):
        for b in range(a+1,49):
            if rel(V[a],V[b]):
                cons.append(Z[a,b]==0)
    # block constancy on {v,u}
    cons += [Z[v,v]==Z[v,u], Z[u,u]==Z[v,u]]
    prob=cp.Problem(cp.Maximize(cp.sum(Z)),cons)
    t=time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="SCS",eps=1e-8, max_iters=20000)
    print("pair",pair,"status",prob.status,"max <J,Z>",None if prob.value is None else round(float(prob.value),9),"theta^2",round(theta**2,9),"dt",round(time.time()-t,2))
    if prob.value is not None:
        print("   gap",float(prob.value)-theta**2)
