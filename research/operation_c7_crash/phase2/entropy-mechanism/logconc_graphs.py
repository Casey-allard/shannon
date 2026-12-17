import numpy as np, math, itertools, json

def kkt_candidates(W):
    """all KKT candidate values for min p^T W p over simplex, p>=0."""
    n=W.shape[0]; best=float('inf'); bestS=None
    for mask in range(1,1<<n):
        S=[i for i in range(n) if mask>>i&1]
        M=W[np.ix_(S,S)]
        try:
            ones=np.ones(len(S))
            sol=np.linalg.solve(M,ones)
        except np.linalg.LinAlgError:
            continue
        den=ones@sol
        if den<=0: continue
        m=1.0/den
        p=np.zeros(n); p[S]=m*sol
        if p[S].min()< -1e-10: continue
        Wp=W@p
        if Wp.min() < m-1e-8: continue
        if m<best: best=m; bestS=S
    return best,bestS

def m_of(G,s):
    n=G.shape[0]
    W=np.eye(n)+s*G
    m,S=kkt_candidates(W)
    return m,S

def is_logconc(G,sgrid):
    lg=[]
    for s in sgrid:
        m,S=m_of(G,s)
        if not np.isfinite(m): return None
        lg.append(math.log(m))
    lg=np.array(lg)
    # discrete second differences (non-uniform grid handled via slopes)
    dv=np.diff(lg)/np.diff(sgrid)
    # slope must be nonincreasing
    return bool(np.all(np.diff(dv)<=1e-7*max(1,np.abs(dv).max())))

def all_graphs(n):
    import itertools
    pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
    for bits in range(1<<len(pairs)):
        G=np.zeros((n,n))
        for k,(i,j) in enumerate(pairs):
            if bits>>k&1: G[i,j]=G[j,i]=1
        yield bits,G

sgrid=np.linspace(0.001,0.999,51)
res={}
for n in [4,5]:
    cnt=0; bad=0; badlist=[]
    for bits,G in all_graphs(n):
        ok=is_logconc(G,sgrid)
        cnt+=1
        if not ok:
            bad+=1; badlist.append(bits)
    res[n]=dict(total=cnt,bad=bad,badlist=badlist[:20])
    print('n=',n,'total',cnt,'bad',bad,'badlist',badlist[:10],flush=True)

# random n=6 graphs
rng=np.random.default_rng(0)
bad=0; cnt=0
for it in range(200):
    G=np.zeros((6,6))
    for i in range(6):
        for j in range(i+1,6):
            if rng.random()<0.5: G[i,j]=G[j,i]=1
    ok=is_logconc(G,sgrid); cnt+=1
    if not ok: bad+=1; print('bad6',it,flush=True)
res['random6']=dict(total=cnt,bad=bad)
json.dump(res,open('logconc_graphs.json','w'),indent=1)
print('done',res)

