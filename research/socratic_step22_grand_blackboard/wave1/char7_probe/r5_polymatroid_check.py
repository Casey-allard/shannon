
import numpy as np, itertools
# Check the 'polymatroid' consequence of the inverse-box identity at n=1,2:
#   D <= rk(A)+rk(B) <= sum_y rk(W_y) = q^n D - 2^n sum_x r_x  =>  sum r <= ((q^n-1)/2^n) D
# and the identity itself. Valid families: proper-colouring rank-1 families (D colours).
def graph_data(n):
    pts=list(itertools.product(range(7),repeat=n)); idx={p:i for i,p in enumerate(pts)}
    adj=set()
    for i,p in enumerate(pts):
        for d in itertools.product([-1,0,1],repeat=n):
            if any(d): adj.add((i,idx[tuple((p[j]+d[j])%7 for j in range(n))]))
    return pts,idx,adj

for n in [1,2,3]:
    pts,idx,adj=graph_data(n); N=len(pts)
    col=[-1]*N; nb=[set() for _ in pts]
    for i,j in adj: nb[i].add(j)
    for i in range(N):
        used={col[j] for j in nb[i] if col[j]>=0}; c=0
        while c in used: c+=1
        col[i]=c
    D=max(col)+1
    P=[np.zeros((D,D),dtype=np.int64) for _ in range(N)]
    for i,c in enumerate(col): P[i][c,c]=1
    def boxsum(y):
        S=np.zeros((D,D),dtype=np.int64)
        for dd in itertools.product([0,-1],repeat=n):
            z=tuple((y[j]+dd[j])%7 for j in range(n)); S+=P[idx[z]]
        return S
    Ws=[np.eye(D,dtype=np.int64)-boxsum(y) for y in pts]
    def sig(t):
        s=1
        for x in t: s*=(-1)**(x%7)
        return s
    ok=True
    for xi,x in enumerate(pts):
        L=np.zeros((D,D),dtype=np.int64)
        for yi,y in enumerate(pts):
            s=sig(tuple((x[j]-y[j])%7 for j in range(n)))
            L+=s*Ws[yi]
        if not np.array_equal(L, np.eye(D,dtype=np.int64)-(2**n)*P[xi]): ok=False
    r=[int(np.trace(p)) for p in P]   # rank = trace for idempotents
    sumr=sum(r)
    sumW=sum(int(np.trace(w)) for w in Ws)
    lhs_bound = D <= sumW
    print(f"n={n} D={D} sum_r={sumr} identity={ok} sumW={sumW} D<=sumW={lhs_bound} bound={((7**n-1)/2**n):.4f}D -> {((7**n-1)/2**n)*D:.3f} (sum_r={sumr})",flush=True)
# also check n=1 identity gives O_idem(C7)<=3 exactly (bound value)
print("polymatroid bound values: n=1 -> 3, n=2 -> 12, n=3 -> 42.75")
