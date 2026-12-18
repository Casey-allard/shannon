import numpy as np, itertools, json
W="/home/callard/shannon/"
V367=np.array([list(map(int,l.split())) for l in open(W+"research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt") if l.strip()])
V108=np.array([list(map(int,l.split())) for l in open(W+"research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") if l.strip()])
def best_hyperplane(V, rows=None):
    # V: points (rows in Z7^d). Search over all projective nonzero functionals.
    V=np.asarray(V); d=V.shape[1]
    if rows is None: rows=[1]  # normalise first nonzero coefficient to 1
    best=(0,None,None)
    for i in range(d):
        # functionals whose first nonzero index is i
        for rest in itertools.product(range(7), repeat=d-i-1):
            u=[0]*i+[1]+list(rest)
            vals=(V@np.array(u))%7
            cnt=np.bincount(vals,minlength=7)
            j=int(cnt.argmax())
            if cnt[j]>best[0]: best=(int(cnt[j]),u,j)
    return best
# nested: after fixing u_1 (given), restrict to level; then within the affine hyperplane search further functionals independent mod u1
# simpler: pass directly the subset and search all functionals on the ambient (which may repeat u1; that just returns the same level).
for name,V in [("108",V108),("367",V367)]:
    S=V.copy(); hist=[]; u_used=[]
    for step in range(V.shape[1]):
        m,u,j=best_hyperplane(S); hist.append((len(S), m, round(m/len(S),3), u, j));
        # restrict: transform to coordinates where u is first coordinate: pick pivot p with u[p]!=0
        p=next(k for k in range(len(u)) if u[k]!=0)
        # new coords: y_k = x_k for k!=p ; y_p = u.x ; then level y_p=j -> eliminate x_p
        inv=pow(int(u[p]),-1,7)
        Snew=[]
        for x in S:
            if (int(np.dot(u,x)))%7!=j: continue
            y=[int(v) for v in x]
            xp=(j - sum(int(u[k])*int(x[k]) for k in range(len(u)) if k!=p))*inv %7
            y[p]=xp  # represent using solved x_p; drop coordinate p
            Snew.append([y[k] for k in range(len(u)) if k!=p])
        S=np.array(Snew)
        if len(S)==0: break
    print(name, hist)
