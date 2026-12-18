import numpy as np, cvxpy as cp, itertools, time, json, sys
np.set_printoptions(precision=5, suppress=True)

def build_F(d):
    F=[]
    for x in itertools.product([0,1,6],repeat=d):
        if any(x): F.append(tuple(x))
    return F

def face_max(d, ell, phase=0.0, eps=1e-6, solver='SCS', seed=0):
    ell=np.array(ell)%7
    j=[k for k in range(d) if ell[k]%7][0]
    g=d-1; ss=list(itertools.product(range(7),repeat=g)); ns=len(ss)
    F=build_F(d); Frep=[dd for dd in F if next(x for x in dd if x!=0)==1]
    A=[cp.Variable((7,7),symmetric=True) for _ in range(ns)]
    B=[cp.Variable((7,7)) for _ in range(ns)]
    cons=[]; psd=[]
    for s in range(ns):
        cons.append(B[s]==-B[s].T)
        psd.append(cp.bmat([[A[s],-B[s]],[B[s],A[s]]]) >> 0)
    cons.append(sum(cp.trace(A[s]) for s in range(ns))==1)
    cons.append(ns*cp.sum(A[0]) >= 3.3176672073940954**3 - eps)
    for dd in Frep:
        c=int(np.dot(ell,np.array(dd))%7); t=[dd[k] for k in range(d) if k!=j]
        for a in range(7):
            b=(a+c)%7; re=0; im=0
            for si,s in enumerate(ss):
                th=2*np.pi*(sum(s[k]*t[k] for k in range(g))%7)/7
                re=re+np.cos(th)*A[si][a,b]-np.sin(th)*B[si][a,b]
                im=im+np.sin(th)*A[si][a,b]+np.cos(th)*B[si][a,b]
            cons.append(re==0); cons.append(im==0)
    va=np.array([np.cos(2*np.pi*a/7 - phase) for a in range(7)])
    bias=sum(va[a]*A[s][a,a] for s in range(ns) for a in range(7))
    p=cp.Problem(cp.Maximize(bias), cons+psd)
    t0=time.time()
    if solver=='SCS':
        p.solve(solver=solver,eps_abs=1e-8,eps_rel=1e-8,max_iters=50000)
    else:
        p.solve(solver=solver)
    print('solved',solver,ell,p.value,p.status,'%.1fs'%(time.time()-t0), flush=True)
    return p, A, B, ns

if __name__=='__main__':
    ell=tuple(int(x) for x in sys.argv[1].split(',')) if len(sys.argv)>1 else (2,2,3)
    solver=sys.argv[2] if len(sys.argv)>2 else 'SCS'
    p,A,B,ns=face_max(3,ell,solver=solver)
    As=[a.value for a in A]
    # verify: trace, level marginal, bias, value, PSD
    tr=sum(np.trace(a).real for a in As)
    lvl=np.array([sum(As[s][a,a].real for s in range(ns)) for a in range(7)])
    va=np.cos(2*np.pi*np.arange(7)/7)
    bb=float(va@lvl)
    val=ns*float(np.sum(As[0]))
    mineig=min(np.linalg.eigvalsh(a).min() for a in As)
    print('VERIFY trace',tr,'level marginal',np.round(lvl,5),'bias',bb,'value',val,'theta3',3.3176672073940954**3,'min eig A',mineig)
    np.save('d3_face_%s_%s.npy'%(''.join(map(str,ell)),solver), np.array(As))