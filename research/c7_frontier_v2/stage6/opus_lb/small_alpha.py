import itertools, numpy as np, sys
from scipy.optimize import milp, LinearConstraint, Bounds
def strong(ns):
    V=list(itertools.product(*[range(n) for n in ns]))
    # cliques: products of edges {i,i+1}
    cl=[]
    for base in V:
        cl.append([tuple((b+o)%n for b,o,n in zip(base,off,ns)) for off in itertools.product((0,1),repeat=len(ns))])
    idx={v:i for i,v in enumerate(V)}
    M=np.zeros((len(cl),len(V)))
    for r,C in enumerate(cl):
        for v in C: M[r,idx[v]]=1
    return V,M
for ns in eval(sys.argv[1]):
    V,M=strong(ns)
    res=milp(-np.ones(len(V)),constraints=[LinearConstraint(M,-np.inf,1)],integrality=np.ones(len(V)),bounds=Bounds(0,1),options={'time_limit':float(sys.argv[2]) if len(sys.argv)>2 else 600})
    print(ns, 'alpha>=',int(round(-res.fun)), 'bound', getattr(res,'mip_dual_bound',None), res.status, flush=True)
