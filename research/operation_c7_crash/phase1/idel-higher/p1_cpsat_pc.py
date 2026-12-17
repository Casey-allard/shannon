import itertools, math, time, json, sys
import numpy as np
from ortools.sat.python import cp_model

V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]

def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1: yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])

def ev(nn):
    out=[0,0,0]
    for m in range(7):
        w=sum(nn[a]*nn[(a+m)%7] for a in range(7))
        for k in range(3): out[k]+=w*V[m][k]
    return tuple(out)

def triple_set(M):
    S=set()
    for nn in comps(M):
        S.add((ev(nn), ev(tuple(nn[(4*a)%7] for a in range(7))), ev(tuple(nn[(2*a)%7] for a in range(7)))))
    return sorted(S)

reps=[(0,1),(1,0),(1,1),(1,2),(1,3),(1,4),(1,5),(1,6)]
Ds=[(1,0),(0,1),(1,1),(1,6)]

def val(e):
    return e[0]+e[1]*2*math.cos(2*math.pi/7)+e[2]*2*math.cos(4*math.pi/7)

def a_from_triples(tri,M):
    # tri[i] = ((e-vecs of 2x,2y,2w)) ; compute a(d) for all d in Z7^2
    # Nhat(0)=M^2 ; for class i rep reps[i], Nhat(k*rep)=val(tri[i][r])/2 for k=1,2,4 and mirrored.
    Nh={}
    for i,xi in enumerate(reps):
        for r,k in enumerate((1,2,4)):
            v=val(tri[i][r])/2.0
            for s in (1,-1):
                key=tuple((s*k*a)%7 for a in xi)
                Nh[key]=v
    assert len(Nh)==48
    a=np.zeros((7,7))
    for d0 in range(7):
        for d1 in range(7):
            s=complex(0)
            for xi,v in Nh.items():
                s+=v*np.exp(-2j*math.pi*(xi[0]*d0+xi[1]*d1)/7)
            a[d0,d1]=(M*M+s.real)/(49*M)
    return a

def solve(M, tl=300):
    T=triple_set(M); nt=len(T)
    tup=[tuple(list(t[0])+list(t[1])+list(t[2])) for t in T]
    model=cp_model.CpModel()
    vars=[]
    for i in range(8):
        vs=[model.NewIntVar(-10**7,10**7,f"c{i}_{k}") for k in range(9)]
        model.AddAllowedAssignments(vs,tup); vars.append(vs)
    for di,d in enumerate(Ds):
        m=[[ (sum(reps[i][k]*d[k] for k in range(2))%7)*r%7 for r in (1,2,4)] for i in range(8)]
        for comp in range(3):
            gens=[]
            for i in range(8):
                for r in range(3):
                    c=V[m[i][r]][comp]
                    if c: gens.append(c*vars[i][3*r+comp])
            model.Add(sum(gens)==(-2*M*M if comp==0 else 0))
    # a(0)=1: sum_{xi!=0} Nhat(xi) = 49M - M^2  ->  sum_i sum_r X_i^(r) = 2(49M-M^2) e0
    for comp in range(3):
        model.Add(sum(vars[i][3*r+comp] for i in range(8) for r in range(3))==((49*M-M*M) if comp==0 else 0))
    model.AddDecisionStrategy([v for vs in vars for v in vs], cp_model.CHOOSE_FIRST, cp_model.SELECT_MIN_VALUE)
    solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=tl; solver.parameters.num_search_workers=16
    t0=time.time(); st=solver.Solve(model); print("M",M,"status",solver.StatusName(st),"time",round(time.time()-t0,1), flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol=[]
        for i in range(8):
            v=[solver.Value(x) for x in vars[i]]
            sol.append(tuple((tuple(v[0:3]),tuple(v[3:6]),tuple(v[6:9]))))
        json.dump([[list(sol[i][r]) for r in range(3)] for i in range(8)], open(f"pc_M{M}_sol.json","w"))
        a=a_from_triples(sol,M)
        Dset=set((d0,d1) for d0 in (0,1,6) for d1 in (0,1,6)) - {(0,0)}
        print("max |a| on D", max(abs(a[d]) for d in Dset))
        print("min a over all d", a.min(), "max a", a.max())
        print("a(0)",a[0,0],"sum a",a.sum())
        if max(abs(a[d]) for d in Dset)<1e-6 and a.min()>-1e-7 and a.max()<1+1e-7:
            print("PC M=%d FEASIBLE (VALID)" % M)
            print("a="); print(np.round(a,4))
    return st, locals().get("sol")

if __name__=="__main__":
    solve(11,300)
    solve(10,300)
