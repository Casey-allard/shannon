import numpy as np, cvxpy as cp, itertools, time, json
from reduced_sdp import build_F

def face_max_bias(d, ell, phase=0.0, eps=1e-6, solver='SCS'):
    ell=np.array(ell)%7; j=[k for k in range(d) if ell[k]%7][0]; g=d-1
    ss=list(itertools.product(range(7),repeat=g)); ns=len(ss)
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
    p.solve(solver=solver,eps_abs=1e-8,eps_rel=1e-8,max_iters=50000)
    return p.value, p.status, time.time()-t0

if __name__=='__main__':
    out={}
    for lab in [(1,1,3),(2,2,3),(2,3,3),(1,2,3),(1,3,3)]:
        v,st,tt=face_max_bias(3,lab,0.0)
        out[str(lab)]=v
        print('d3 face max diag bias',lab,v,st,tt, flush=True)
        with open('d3_face_max_diag.json','w') as f: json.dump(out,f,indent=1)