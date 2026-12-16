import numpy as np, json, math, itertools

def cycle_W(q,s):
    W=np.eye(q)*1.0
    for x in range(q): W[x,(x+1)%q]+=s; W[x,(x-1)%q]+=s
    return W

def solve_d1_exact(s):
    W=cycle_W(7,s); best=np.inf; bp=None; bestsup=None
    for r in range(1,8):
        for S in itertools.combinations(range(7),r):
            S=list(S); WS=W[np.ix_(S,S)]
            try:
                z=np.linalg.solve(WS, np.ones(len(S)))
            except np.linalg.LinAlgError: continue
            if np.any(z<=0): continue
            mu=1.0/z.sum()
            if mu<best-1e-14:
                best=mu; bp=np.zeros(7); bp[S]=mu*z; bestsup=S
    return best,bp,bestsup

def stats(p,s):
    q=7; F=np.exp(-2j*np.pi*np.outer(np.arange(q),np.arange(q))/q)
    ph=F@p; pn=np.sum(p**2)
    Ppass=float(np.sum(np.abs(ph[[0,1,2,5,6]])**2)/(7*pn))
    h=np.zeros((q,q)); u1=1/(2*np.cos(np.pi/7));
    for x in range(q):
        h[x,(x+1)%q]=u1; h[x,(x-1)%q]=u1
    h[np.arange(q),np.arange(q)]=1.0
    R=float(p@h@p/pn)
    A=np.zeros((q,q))
    for x in range(q): A[x,(x+1)%q]=1; A[x,(x-1)%q]=1
    W=cycle_W(q,s); dE=2*p@(A@p); Lam=s/(p@W@p)*dE
    return Ppass,R,Lam,pn

if __name__=='__main__':
    u1=1/(2*np.cos(np.pi/7))
    out=[]
    ss=np.sort(np.concatenate([np.linspace(u1,0.62,14), np.linspace(0.62,1.0,20)]))
    for s in ss:
        e,p,S=solve_d1_exact(s)
        Ppass,R,Lam,pn=stats(p,s)
        out.append(dict(s=float(s),E=float(e),invE=float(1/e),Ppass=Ppass,R=R,Lam=float(Lam),pn=float(pn),supp=S))
        print(f's={s:.4f} 1/E={1/e:.5f} supp={S} Ppass={Ppass:.5f} R={R:.5f} Lam={Lam:.4f} pn={pn:.4f}', flush=True)
    json.dump(out, open('r2_thermo_passband_d1_results.json','w'), indent=1)