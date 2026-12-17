import numpy as np, math, json, itertools
np.set_printoptions(precision=10, suppress=True)

def W1(s):
    A=np.zeros((7,7))
    for i in range(7):
        A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
    return np.eye(7)+s*A

def kronpow(M,n):
    R=np.array([[1.0]])
    for _ in range(n): R=np.kron(R,M)
    return R

def a_count_matrix(n):
    # for state x in {0..6}^n, vector digits; a(x,y)=#coords with y_i = x_i +-1
    N=7**n
    digs=np.array([np.unravel_index(i,(7,)*n) for i in range(N)])
    # brute for n<=3
    D=np.zeros((N,N),dtype=np.int8)
    for i in range(N):
        x=digs[i]
        for j in range(N):
            y=digs[j]
            d=np.abs(x-y); d=np.minimum(d,7-d)
            D[i,j]=np.sum(d==1)
    return D

def support_opt(W, s, S, a):
    # S: list of states (int); returns m,p,g,M,etc or None if not PD/KKT
    WS=W[np.ix_(S,S)]
    try:
        u=np.linalg.solve(WS,np.ones(len(S)))
    except np.linalg.LinAlgError:
        return None
    ss=u.sum()
    if ss<=0: return None
    m=1.0/ss
    p=np.zeros(len(S)); p[:]=m*u
    if p.min()<=-1e-12: return None
    Wp=W[:,S]@p
    dual=Wp.min()-m
    out={'m':float(m),'p':p,'S':S,'dual':float(dual),'u':u}
    return out

def terms(W, s, S, p, a):
    # exact envelope terms for support S
    WS=W[np.ix_(S,S)]
    u=np.linalg.solve(WS,np.ones(len(S)))
    m=1.0/u.sum()
    N=W.shape[0]
    q=np.zeros(N)
    q[S]=p[S]*(W[:,S]@p)[S]  # diagonal only
    # full q matrix over pairs of support states needed: q(x,y)=p_x p_y W_xy/m
    pn=np.zeros(N); pn[S]=p
    Q=(pn[:,None]*pn[None,:]*W)/m
    mvec=np.arange(N)
    # expect over q: use Q (N x N)
    E=float((Q*a).sum())
    E2=float((Q*a*a).sum())
    Var=E2-E*E
    # h(x)=E_q[a|X=x]
    h=(Q*a).sum(axis=1)/np.maximum(Q.sum(axis=1),1e-300)
    mu=E
    gp=( (a/s)*W.dot(pn) ) - ( (E/s)*m )*0  # placeholder
    # W'p = (a/s) W p
    Wp=W.dot(pn)
    Wprime_p=(a.dot(pn)*0) # not used
    Wp_mat=(a*W)/s
    Wprime_p=Wp_mat.dot(pn)
    mprime=float(pn.dot(Wprime_p))
    g=Wprime_p[S]-mprime
    # tangent-space inverse of WS
    Minv=np.linalg.inv(WS)
    M=Minv - np.outer(Minv@np.ones(len(S)), Minv@np.ones(len(S)))/(np.ones(len(S))@Minv@np.ones(len(S)))
    resp=float(g@M@g)
    varE=Var-E
    logm2=(varE)/(s*s) - 2*resp/m
    logm2_alt=(varE)/(s*s) - resp/m
    return dict(E=E,Var=Var,varE=varE,resp=resp,logm2=logm2,logm2_alt=logm2_alt,m=m,
                h=h[S].copy(), g=g.copy(), mprime=mprime)

# n=1 global via supports
s_vals=[u for u in [0.5549581320873712,0.57,0.59,0.6,0.615,0.62,0.65,0.7,0.8,0.9,1.0]]
print('=== n=1 supports ===')
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
for s in s_vals:
    W=W1(s)
    best=None
    for r in range(1,8):
        for S in itertools.combinations(range(7),r):
            if 0 not in S: continue  # translation fix only for search; but just enumerate all anyway
            r0=support_opt(W,s,list(S),None)
            if r0 is None: continue
            if r0['dual']<-1e-9: continue
            if best is None or r0['m']<best['m']-1e-12: best=r0
    # also all supports not anchored (symmetry) - skip, translational symmetry means anchored enough
    print(s, 'm=%.10f'%best['m'], 'supp',len(best['S']), best['S'], 'dual',best['dual'])
