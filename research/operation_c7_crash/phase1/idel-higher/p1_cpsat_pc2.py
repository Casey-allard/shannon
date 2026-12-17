import itertools, math, time, json
import numpy as np
from ortools.sat.python import cp_model

# e-basis: (a,b,c) <-> a + b*e1 + c*e2, e1=2cos(2pi/7), e2=2cos(4pi/7)
# e1^2=2+e2 ; e2^2=1-e1-e2 ; e1e2=-1-e2
# V[t] = e-coords of 2cos(2pi t/7), t=0..6
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]

def mulmat(mu):
    """3x3 matrix (list of 3 rows) for multiplication by mu=(p,q,r): result coords from input coords"""
    p,q,r=mu
    return [[p, -r+2*q, -q+r],[q, p, -r],[r, q-r, p-q-r]]

def mvec(M,v):
    return tuple(sum(M[i][j]*v[j] for j in range(3)) for i in range(3))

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

def evaluate_coset(M, tri, i, r):
    # value in R of e-coords
    e=tri[i][r]; e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
    return e[0]+e[1]*e1+e[2]*e2

def solve(M, tl=300, verbose=True):
    T=triple_set(M); nt=len(T)
    tup=[tuple(list(t[0])+list(t[1])+list(t[2])) for t in T]
    model=cp_model.CpModel()
    vars=[]
    for i in range(8):
        vs=[model.NewIntVar(-10**7,10**7,f"c{i}_{k}") for k in range(9)]
        model.AddAllowedAssignments(vs,tup); vars.append(vs)
    # zero equations: sum_i sum_r MulMat(V[rm]) X_{i,r} = -2 M^2 e0
    for d in Ds:
        ms=[(sum(reps[i][k]*d[k] for k in range(2))%7) for i in range(8)]
        for comp in range(3):
            gens=[]
            for i in range(8):
                for r,rk in enumerate((1,2,4)):
                    MM=mulmat(V[(ms[i]*rk)%7])
                    row=MM[comp]
                    for j in range(3):
                        c=row[j]
                        if c: gens.append(c*vars[i][3*r+j])
            model.Add(sum(gens)==(-2*M*M if comp==0 else 0))
    # sum rule: sum_i sum_r X_{i,r} = (49M - M^2,0,0)
    for comp in range(3):
        model.Add(sum(vars[i][3*r+comp] for i in range(8) for r in range(3))==((49*M-M*M) if comp==0 else 0))
    # decision strategy
    model.AddDecisionStrategy([v for vs in vars for v in vs], cp_model.CHOOSE_FIRST, cp_model.SELECT_MIN_VALUE)
    solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=tl; solver.parameters.num_search_workers=16
    t0=time.time(); st=solver.Solve(model); dt=round(time.time()-t0,1)
    if verbose: print("M",M,"status",solver.StatusName(st),"time",dt, flush=True)
    sol=None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol=[[tuple(solver.Value(x) for x in vars[i][3*r:3*r+3]) for r in range(3)] for i in range(8)]
        json.dump([[list(x) for x in s] for s in sol], open(f"pc_M{M}_sol.json","w"))
        # independent numeric check
        e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
        Nhat={(0,0):M*M}
        for i,xi in enumerate(reps):
            for r,rk in enumerate((1,2,4)):
                v=sol[i][r][0]+sol[i][r][1]*e1+sol[i][r][2]*e2
                for sgn in (1,-1):
                    Nhat[tuple((sgn*rk*t)%7 for t in xi)]=v
        zeta=np.exp(2j*np.pi/7)
        a=np.array([[ (M*M+sum(v*zeta**(-(xi[0]*d0+xi[1]*d1)) for xi,v in Nhat.items() if xi!=(0,0)))/(49*M) for d1 in range(7)] for d0 in range(7)]).real
        Dset=set(tuple(x%7 for x in dd) for dd in itertools.product([-1,0,1],repeat=2) if dd!=(0,0))
        print("  check: max|a| on D=",max(abs(a[tuple(d)]) for d in Dset)," min a=",a.min()," max a=",a.max())
    return st, sol

if __name__=="__main__":
    solve(11,600)
    solve(10,600)
