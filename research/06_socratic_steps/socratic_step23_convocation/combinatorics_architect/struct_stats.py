import json, numpy as np, itertools, collections
W = "/home/callard/shannon/"
def load(path, key="vertices"):
    j=json.load(open(W+path)); V=j[key] if isinstance(j,dict) else j
    return np.array(V, dtype=int)
# 367 witness: list of 5-tuples
V367 = np.array([list(map(int,l.split())) for l in open(W+"research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt") if l.strip()])
V108 = np.array([list(map(int,l.split())) for l in open(W+"research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt") if l.strip()])
print("sizes", len(V367), len(V108))
def indep(V):
    n=len(V); D=np.abs(V[:,None,:]-V[None,:,:]); D=np.minimum(D,7-D); return not np.any((D.max(axis=2)<=1)&(np.eye(n)==0))
print("367 indep?", indep(V367), "108 indep?", indep(V108))
# coordinate slice size distributions
for name,V in [("367",V367),("108",V108)]:
    d=V.shape[1]; print("==",name,"d",d)
    # mean over coords: distribution of coordinate slices
    for i in range(d):
        c=collections.Counter(V[:,i]); print(" coord",i,"slice sizes",sorted(c.values()))
# affine hyperplane max occupancy: enumerate nonzero linear functionals up to scaling (projective points)
def proj_points(d):
    # normalized: first nonzero =1
    pts=[]
    for v in itertools.product(range(7),repeat=d):
        if all(x==0 for x in v): continue
        fn=next(x for x in v if x!=0)
        if fn!=1: continue
        pts.append(v)
    return np.array(pts)
for name,V in [("367",V367),("108",V108)]:
    d=V.shape[1]; P=proj_points(d); occ=np.empty((len(P),7),dtype=int)
    for i,ell in enumerate(P):
        vals=(V@ell)%7; occ[i]=np.bincount(vals,minlength=7)
    print(name,"num functionals",len(P),"max hyperplane occ",occ.max(),"mean max per ell",occ.max(axis=1).mean())
    # top entries
    flat=np.sort(occ.ravel())[::-1][:20]; print("top occ",flat)
