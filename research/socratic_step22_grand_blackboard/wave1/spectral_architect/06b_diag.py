import numpy as np, math, importlib.util, sys
spec=importlib.util.spec_from_file_location("tm","06_theta_mix.py")
# don't execute whole; just re-define needed
def mat(q,off):
    M=np.zeros((q,q))
    for i in range(q): M[i,i]=1.0; M[i,(i+1)%q]=off; M[i,(i-1)%q]=off
    return M
U1_7=1.0/(2*math.cos(math.pi/7))
def apply_mixed(p,d,k,beta=1.0,q=7,u1=None):
    if u1 is None: u1=U1_7 if q==7 else 1.0/(2*math.cos(math.pi/5))
    L=mat(q,u1); Q=mat(q,beta); X=p.reshape((q,)*d)
    for ax in range(d):
        M=L if ax<d-k else Q
        X=np.tensordot(M,X,axes=([1],[ax])); X=np.moveaxis(X,0,ax)
    return X.reshape(-1)
rng=np.random.default_rng(0)
d,k=2,1; q=7; beta=1.0
L=mat(q,U1_7); Q=mat(q,beta); M=np.kron(L,Q)
p=rng.random(q**d); p/=p.sum()
print("apply vs kron:", np.max(np.abs(apply_mixed(p,d,k,beta,q)-M@p)))
E=p@M@p
print("E",E, "1/E",1/E)
# random restarts + projected gradient (Frank-Wolfe) on quadratic
best=(1e9,None)
def fw(p,M,it=20000):
    N=len(p)
    for it in range(it):
        g=M@p; j=int(np.argmin(g)); E=float(p@g); den=1-2*g[j]+E
        t=min(1.0,max(0.0,(E-g[j])/den)) if den>1e-15 else 1.0
        if t<1e-15: break
        p=(1-t)*p; p[j]+=t
    return p, float(p@M@p)
for trial in range(200):
    # start from random support of small size, or dirichlet with small alpha
    if trial%2==0:
        p=rng.dirichlet(np.ones(q**d)*0.1)
    else:
        p=rng.dirichlet(np.ones(q**d)*0.5)
    p,E=fw(p,M,it=5000)
    if E<best[0]: best=(E,p.copy()); print("trial",trial,"E",E,"Psi",1/E, flush=True)
print("BEST Psi",1/best[0])
s=np.where(best[1]>1e-6)[0]; print("support size",len(s), s)
