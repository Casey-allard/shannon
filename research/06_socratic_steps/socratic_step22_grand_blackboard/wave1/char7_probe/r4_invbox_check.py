
import numpy as np, itertools
# ---- inverse-box identity check on valid idempotent families, char 0 and char 7 ----
def graph_adj(n):
    pts=list(itertools.product(range(7),repeat=n))
    idx={p:i for i,p in enumerate(pts)}
    adj=set()
    for i,p in enumerate(pts):
        for d in itertools.product([-1,0,1],repeat=n):
            if any(d):
                q=tuple((p[j]+d[j])%7 for j in range(n))
                adj.add((i,idx[q]))
    return pts, idx, adj

def greedy_coloring(n):
    pts,idx,adj=graph_adj(n)
    nb=[set() for _ in pts]
    for i,j in adj: nb[i].add(j)
    col=[-1]*len(pts)
    for i in range(len(pts)):
        used={col[j] for j in nb[i] if col[j]>=0}
        c=0
        while c in used: c+=1
        col[i]=c
    return col,max(col)+1

for n in [1,2,3]:
    pts,idx,adj=graph_adj(n)
    col,nc=greedy_coloring(n)
    # adjacency check
    ok=all(col[i]!=col[j] for i,j in adj)
    print("n",n,"greedy colours",nc,"proper",ok,flush=True)
    if nc>60: continue
    D=nc
    P=[np.zeros((D,D),dtype=np.int64) for _ in pts]
    for i,c in enumerate(col): P[i][c,c]=1
    # build W_y = I - sum_{Delta in {0,1}^n} P_{y+Delta}
    def box(y):
        S=np.zeros((D,D),dtype=np.int64)
        for d in itertools.product([0,-1],repeat=n):
            z=tuple((y[j]+d[j])%7 for j in range(n))
            S+=P[idx[z]]
        return S
    Ws=[]
    for y in pts:
        Ws.append(np.eye(D,dtype=np.int64)-box(y))
    # sigma
    def sig(t): 
        s=1
        for x in t: s*=(-1)**(x%7)   # (-1)^{t mod 7}
        return s
    for mod in [None,7]:
        okid=True
        for xi,x in enumerate(pts):
            L=np.zeros((D,D),dtype=np.int64)
            for yi,y in enumerate(pts):
                t=tuple((x[j]-y[j])%7 for j in range(n))
                s=sig(t)
                L=(L+s*Ws[yi])
            target=(np.eye(D,dtype=np.int64)- (2**n)*P[xi])
            if mod: 
                diff=(L-target)%7
                bad=np.any(diff!=0)
                # also check idempotency of W and P mod 7
            else:
                bad=not np.array_equal(L,target)
            if bad: okid=False
        print("   identity mod",mod,":",okid,flush=True)
