import numpy as np, cvxpy as cp, itertools, time, json, warnings
from reduced_sdp import build_F

def reduced_data(d, ell):
    ell=np.array(ell)%7; j=[k for k in range(d) if ell[k]%7][0]; g=d-1
    ss=list(itertools.product(range(7),repeat=g)); ns=len(ss)
    F=build_F(d); Frep=[dd for dd in F if next(x for x in dd if x!=0)==1]
    return ell,j,g,ss,ns,F,Frep

def solve_biased(d, ell, delta, phase, solver='SCS', eps=1e-8):
    ell,j,g,ss,ns,F,Frep=reduced_data(d,ell)
    A=[cp.Variable((7,7),symmetric=True) for _ in range(ns)]
    B=[cp.Variable((7,7)) for _ in range(ns)]
    cons=[]; psd=[]
    for s in range(ns):
        cons.append(B[s]==-B[s].T)
        psd.append(cp.bmat([[A[s],-B[s]],[B[s],A[s]]]) >> 0)
    cons.append(sum(cp.trace(A[s]) for s in range(ns))==1)
    if delta is not None:
        va=np.array([np.cos(2*np.pi*a/7 - phase) for a in range(7)])
        cons.append(sum(va[a]*A[s][a,a] for s in range(ns) for a in range(7)) >= delta)
    for dd in Frep:
        c=int(np.dot(ell,np.array(dd))%7); t=[dd[k] for k in range(d) if k!=j]
        for a in range(7):
            b=(a+c)%7; re=0; im=0
            for si,s in enumerate(ss):
                th=2*np.pi*(sum(s[k]*t[k] for k in range(g))%7)/7
                re=re+np.cos(th)*A[si][a,b]-np.sin(th)*B[si][a,b]
                im=im+np.sin(th)*A[si][a,b]+np.cos(th)*B[si][a,b]
            cons.append(re==0); cons.append(im==0)
    p=cp.Problem(cp.Maximize(ns*cp.sum(A[0])), cons+psd)
    t0=time.time()
    if solver=='SCS':
        p.solve(solver='SCS',eps_abs=eps,eps_rel=eps,max_iters=50000,verbose=False)
    else:
        p.solve(solver='CLARABEL',tol_gap_abs=1e-10,tol_gap_rel=1e-10,tol_feas=1e-10,max_iter=500)
    return p.value, p.status, time.time()-t0

if __name__=='__main__':
    import json
    # phase of the top character of the d3 chiral 33-code
    dd=json.load(open('/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json'))
    V=[tuple(int(t) for t in x) for x in dd['vertices']]
    w=np.exp(2j*np.pi/7); ell=(1,1,3)
    S=sum(w**(sum(l*x for l,x in zip(ell,v))%7) for v in V)
    print('S',S,'abs',abs(S),'phase',np.angle(S),'bias',abs(S)/33)
    c0=float(np.angle(S))%(2*np.pi/7); c0=min(c0,2*np.pi/7-c0)
    print('c0 eff',c0)
    res={}
    for ph in [0.0, c0, np.pi/14, np.pi/7]:
        v,st,tt=solve_biased(3,ell,0.7077,float(ph))
        print('phase',ph,'val',v,st,'time',tt, flush=True)
        res[str(ph)]=v
        with open('d3_bc_phase_probe.json','w') as f: json.dump(res,f,indent=1)