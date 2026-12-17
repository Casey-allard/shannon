import numpy as np, cvxpy as cp, itertools, time, warnings
np.set_printoptions(precision=5, suppress=True)

def build_F(d):
    F=[]
    for x in itertools.product([0,1,6],repeat=d):
        if any(x): F.append(tuple(x))
    return F

def reduced_solve(d, ell, delta, phase, verbose=False):
    ell=np.array(ell)%7
    j=[k for k in range(d) if ell[k]%7][0]
    inv=pow(int(ell[j]),-1,7)
    g=d-1
    ss=list(itertools.product(range(7),repeat=g)) if g>0 else [()]
    ns=len(ss)
    F=build_F(d)
    A=[cp.Variable((7,7),symmetric=True) for _ in range(ns)]
    B=[cp.Variable((7,7)) for _ in range(ns)]
    cons=[]; psd=[]
    for s in range(ns):
        cons.append(B[s]==-B[s].T)
        psd.append(cp.bmat([[A[s],-B[s]],[B[s],A[s]]]) >> 0)
    # trace = sum_{s,a} A_s[a,a] = 1
    cons.append(sum(cp.trace(A[s]) for s in range(ns))==1)
    # bias: sum_a v_a sum_s A_s[a,a] >= delta
    va=np.array([np.cos(2*np.pi*a/7 - phase) for a in range(7)])
    cons.append(sum(va[a]*A[s][a,a] for s in range(ns) for a in range(7)) >= delta)
    # edge constraints: for each delta edge, c=L.delta, t=delta without j
    for dd in F:
        c=int(np.dot(ell,np.array(dd))%7)
        t=[dd[k] for k in range(d) if k!=j]
        for a in range(7):
            b=(a+c)%7
            re=0; im=0
            for si,s in enumerate(ss):
                th=2*np.pi*(sum(s[k]*t[k] for k in range(g))%7)/7
                re=re+np.cos(th)*A[si][a,b]-np.sin(th)*B[si][a,b]
                im=im+np.sin(th)*A[si][a,b]+np.cos(th)*B[si][a,b]
            cons.append(re==0); cons.append(im==0)
    # objective = 49 * sum_ab A_0[a,b]
    obj=ns*cp.sum(A[0])
    p=cp.Problem(cp.Maximize(obj), cons+psd)
    t0=time.time()
    with warnings.catch_warnings(record=True) as ww:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    if verbose: print('solve d=%d ell=%s delta=%s phase=%s val=%s status=%s t=%.1f'%(d,tuple(ell),delta,phase,p.value,p.status,time.time()-t0))
    return p.value, p.status, time.time()-t0, p

if __name__=='__main__':
    print('--- d=2 validation ---')
    for delta,ph in [(0.0,0.0),(0.7115,0.0)]:
        v,st,tt,p=reduced_solve(2,(1,3),delta,ph,verbose=True)
        print(' value',v,'status',st,'time',tt)