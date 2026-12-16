import sys, numpy as np
sys.path.insert(0,'/home/callard/shannon/scripts')
from calibration_suite import build_g27
verts,A=build_g27(); A=np.asarray(A,float); n=27
adj=[set(np.where(A[i]>0)[0]) for i in range(n)]

# enumerate all independent sets of maximum size via simple backtracking
best=0; maxis=[]
def rec(cand, cur):
    global best, maxis
    if len(cur)+len(cand) < best: return
    if not cand:
        if len(cur)>best: best=len(cur); maxis=[tuple(cur)]
        elif len(cur)==best: maxis.append(tuple(cur))
        return
    v=cand[0]
    rec(cand[1:], cur)   # skip v
    nc=[u for u in cand[1:] if u not in adj[v]]
    rec(nc, cur+[v])
rec(list(range(n)), [])
print('alpha',best,'#maxIS',len(maxis))

L=np.eye(n)+0.2*A; Q=np.eye(n)+A
def fw(M,p0,iters=3000):
    p=np.maximum(p0.copy(),0); p/=p.sum()
    for it in range(iters):
        g=M@p; E=float(p@g); j=int(np.argmin(g))
        if E-g[j] < 1e-14*max(1.0,abs(E)): break
        den=E-2*g[j]+M[j,j]
        t=(E-g[j])/den if den>1e-18 else 1.0
        t=min(1.0,max(0.0,t)); p=(1-t)*p; p[j]+=t
    return p
def kkt_dense(M,p):
    S=np.where(p>1e-9)[0]
    if len(S)==0 or len(S)>150: return None
    try: w=np.linalg.solve(M[np.ix_(S,S)],np.ones(len(S)))
    except np.linalg.LinAlgError: return None
    if np.any(w<=0): return None
    w=w/w.sum(); q=np.zeros(M.shape[0]); q[S]=w
    return q,float(q@(M@q))
def minE_dense(M, starts, nstarts=60, seed=0):
    rng=np.random.default_rng(seed); N=M.shape[0]; best=1e9; bp=None
    starts=list(starts)
    for t in range(nstarts):
        starts.append(rng.dirichlet(np.ones(N)*0.3) if t%2==0 else rng.random(N))
    for p0 in starts:
        p=fw(M,p0); r=kkt_dense(M,p)
        if r is not None: p,E=r
        else: E=float(p@(M@p))
        if E<best: best=E; bp=p
    return best,bp

ISseeds=[]
for S in maxis:
    p=np.zeros(n); p[list(S)]=1.0/len(S); ISseeds.append(p)
E11,bp=minE_dense(Q, ISseeds, 80, 2)
print('G27 Psi_{1,1} =',1/E11,'minE',E11,'alpha=6 -> 1/alpha',1/6)
E10,_=minE_dense(L, ISseeds, 60, 1); print('G27 Psi_{1,0} =',1/E10)

# d=2 with seed: diagonal IS {(s,s)} and other structured IS seeds
diagseeds=[]
for S in maxis:
    idx=np.array([s*n+s for s in S]); p=np.zeros(n*n); p[idx]=1/len(S); diagseeds.append(p)
# also product-like: pairs (s,t) with s,t in different IS? unknown independent; use random sparse seeds
for nm,(Aa,Bb) in [('k0',(L,L)),('k1',(L,Q)),('k2',(Q,Q))]:
    def mv(p): X=p.reshape(n,n); return (Aa@X@Bb.T).ravel()
    def fw_mv(p0,iters=3000):
        p=np.maximum(p0.copy(),0); p/=p.sum()
        for it in range(iters):
            g=mv(p); E=float(p@g); j=int(np.argmin(g))
            if E-g[j]<1e-14*max(1.0,abs(E)): break
            den=E-2*g[j]+1.0; t=(E-g[j])/den if den>1e-18 else 1.0
            t=min(1.0,max(0.0,t)); p=(1-t)*p; p[j]+=t
        return p
    rng=np.random.default_rng(11); bestE=1e9; bp=None
    starts=list(diagseeds)+[np.ones(n*n)/(n*n)]
    for t in range(40):
        starts.append(rng.dirichlet(np.ones(n*n)*0.3) if t%2==0 else rng.random(n*n))
    for p0 in starts:
        p=fw_mv(p0); E=float(p@mv(p))
        if E<bestE: bestE=E; bp=p
    print('G27 Psi_{2,%s} ='%nm[1],1/bestE, ' root', (1/bestE)**0.5)
