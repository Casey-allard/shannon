import numpy as np, math, json
def mat(q,off):
    M=np.zeros((q,q))
    for i in range(q): M[i,i]=1.0; M[i,(i+1)%q]=off; M[i,(i-1)%q]=off
    return M
U1=1.0/(2*math.cos(math.pi/7))
def apply_mixed(p,d,k,beta=1.0,q=7):
    L=mat(q,U1); Q=mat(q,beta); X=p.reshape((q,)*d)
    for ax in range(d):
        Mx=L if ax<d-k else Q
        X=np.tensordot(Mx,X,axes=([1],[ax])); X=np.moveaxis(X,0,ax)
    return X.reshape(-1)
d,k=2,1; q=7; beta=1.0; N=q**d
M=np.kron(mat(q,U1),mat(q,beta))
# best support from prior run
S=[0,1,2,3,4,5,7,8,9,10,13,17,19,21,22,24,26,27,28,29,30,31,32,34,36,37,39,40,42,47]
def solve_on(S, iters=50):
    S=list(S)
    for it in range(iters):
        Mss=M[np.ix_(S,S)]
        try: qv=np.linalg.solve(Mss,np.ones(len(S)))
        except: break
        if qv.min()<0: 
            # drop most negative
            S.pop(int(np.argmin(qv))); continue
        E=1.0/qv.sum()
        p=np.zeros(N); p[S]=qv/qv.sum()
        g=M@p; j=int(np.argmin(g))
        if g[j] < E-1e-14 and j not in S:
            S.append(j); continue
        return 1/E, p, S
    return None
res=solve_on(S)
print("active set result:", None if res is None else (1/res[0], len(res[2]), res[0]))
# random multi-start active set from random small supports
rng=np.random.default_rng(3); best=0
for trial in range(300):
    s=rng.choice(N, size=rng.integers(5,25), replace=False).tolist()
    r=solve_on(s, iters=100)
    if r and r[0]>best: best=r[0]; print("trial",trial,"psi",best,"supp",len(r[2]))
print("best",best,"target",7+3.3176672073940954)
