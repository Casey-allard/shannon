import itertools, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from collections import defaultdict

Q=7
allt=list(itertools.product(range(Q),repeat=3))
def signvec(t): return tuple(min(x,Q-x) for x in t)

def make_group(perms, signs):
    G=[]
    for p in perms:
        for sg in signs:
            G.append((p,sg))
    return G

def act(g,v):
    p,sg=g
    return tuple((sg[i]*v[p[i]])%Q for i in range(3))

perm_groups={
 'S3': list(itertools.permutations(range(3))),
 'C3': [(0,1,2),(1,2,0),(2,0,1)],
 'S2': [(0,1,2),(1,0,2)],
 'id': [(0,1,2)],
}
sign_groups={
 'all': list(itertools.product([1,-1],repeat=3)),
 'even': [s for s in itertools.product([1,-1],repeat=3) if np.prod(s)==1],
 'id': [(1,1,1)],
 'flipall': [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)] if False else [(-1,-1,-1),(1,1,1)],
}

zeta=np.exp(2j*np.pi/Q)

def solve(C, pg, sg, eq=True, tl=300):
    G=make_group(perm_groups[pg], sign_groups[sg])
    # orbits on d
    oid={}; reps=[]; orbits=[]
    for v in allt:
        if v in oid: continue
        o=set(act(g,v) for g in G)
        idx=len(orbits); orbits.append(o)
        for x in o: oid[x]=idx
        reps.append(v)
    nt=len(orbits)
    sizes=np.array([len(o) for o in orbits],float)
    # zero constraint on any orbit containing a B non-zero vector
    inB=lambda t: all(x in (0,1,Q-1) for x in t)
    zero=[i for i,o in enumerate(orbits) if any(inB(x) and any(y!=0 for y in x) for x in o)]
    # Fourier rows: one per xi orbit; use representative
    xireps=[]; xseen=set()
    for xi in allt:
        if xi in xseen: continue
        xireps.append(xi); xseen |= set(act(g,xi) for g in G)
    F=np.zeros((len(xireps),nt))
    for si,xi in enumerate(xireps):
        for j,o in enumerate(orbits):
            F[si,j]=sum(zeta**(sum(xi[k]*d[k] for k in range(3))%Q) for d in o).real
    cons=[LinearConstraint(F, 0, np.inf)]
    lo=C*C if eq else C*C
    cons.append(LinearConstraint(sizes.reshape(1,-1), lo, C*C if eq else np.inf))
    lb=np.zeros(nt); ub=np.full(nt,float(C))
    t0=[i for i in range(nt) if (0,0,0) in orbits[i]][0]
    lb[t0]=C; ub[t0]=C
    for i in zero: ub[i]=0
    res=milp(np.zeros(nt), integrality=np.ones(nt), bounds=Bounds(lb,ub), constraints=cons, options={"time_limit":tl})
    ok=res.success
    print("C",C,pg,sg,"eq" if eq else "ge","nv",nt,"->",res.status, ("FEAS" if ok else str(res.message)[:50]),flush=True)
    if ok:
        x=np.round(res.x).astype(int)
        print("  sum",int(sizes@x),"Nhatmin",float(F@x).min(),"max",int(x.max()))
        return x,orbits
    return None,orbits

if __name__=="__main__":
    for C in (36,):
        for pg in ("S3","C3","S2","id"):
            for sg in ("all","even","id"):
                solve(C,pg,sg,eq=True,tl=120)
