import numpy as np, math
from scipy.spatial import ConvexHull
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
for M in (10,11,34,35,36):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    V=np.unique(T[:,0:3],axis=0).astype(float)
    h=ConvexHull(V)
    print("M",M,"nV",len(V),"facets",len(h.equations), "area",h.area, "vol",h.volume)
    eq=h.equations
    # evaluate facet normals: count how many are just e.g. coordinate/linear forms
    # print first 10 facet normals rounded
    for k in range(min(8,len(eq))): print("   ",np.round(eq[k],4))
    # distribution of normal directions: check simple forms such as a (trace), value, etc
    # trace = 3a-b-c ; value=(a+b e1+c e2)/2
    ns=eq[:,0:3]
    # normalize
    nn=ns/np.linalg.norm(ns,axis=1)[:,None]
    from collections import Counter
    c=Counter()
    for v in nn: c[tuple(np.round(v,4))]+=1
    print("  distinct normals",len(c),"top",c.most_common(5))
    # check if normals align with trace (3,-1,-1) or value (1,e1,e2), coordinate axes
    for name,d in [("trace",np.array([3,-1,-1.])),("value",np.array([1,e1,e2])),("a",np.array([1,0,0.])),("b",np.array([0,1,0.])),("c",np.array([0,0,1.]))]:
        d=d/np.linalg.norm(d); sim=np.abs(nn@d)
        print("   align",name,"max",round(sim.max(),4), "count>0.999",int((sim>0.999).sum()))