"""Exploratory laboratory: level-2 Lasserre/SOS stable-set SDP on C5,C7.

Not a candidate result: finite-level only, not submultiplicative.  Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error explore_lasserre2.py
"""
import itertools, warnings, numpy as np, cvxpy as cp

def independent_mask(n, edges):
    E=set()
    for i,j in edges: E.add((min(i,j),max(i,j)))
    def ok(U):
        U=list(U)
        for a in range(len(U)):
            for b in range(a+1,len(U)):
                if (min(U[a],U[b]),max(U[a],U[b])) in E: return False
        return True
    return ok

def lasserre2(n,edges,A=None,solver='CLARABEL',verbose=False):
    ok=independent_mask(n,edges)
    # monomials of degree <=2 that are nonzero on feasible set (independent subsets)
    monos=[()]+[(i,) for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if ok((i,j)): monos.append((i,j))
    M=len(monos)
    # variables for independent subsets up to size 4
    vars={}
    cons=[]

def lasserre2(n,edges,solver='CLARABEL',max_deg=2):
    ok=independent_mask(n,edges)
    monos=[()]+[(i,) for i in range(n)]
    for r in range(2,max_deg+1):
        for S in itertools.combinations(range(n),r):
            if ok(S): monos.append(S)
    # union variables: independent subsets up to size 2*max_deg
    maxu=2*max_deg
    Yset={}
    idx=0
    for r in range(maxu+1):
        for S in itertools.combinations(range(n),r):
            if ok(S):
                Yset[S]=idx; idx+=1
    y=cp.Variable(idx)
    # moment matrix
    cons=[y[Yset[()]]==1]
    rows=[];cols=[];vals=[]
    def entry(a,b):
        U=tuple(sorted(set(a)|set(b)))
        if not ok(U): return None
        return y[Yset[U]]
    # build cvxpy matrix expression
    # group by variable to reduce expressions: build via sum of coefficients per variable? M_ij independent entries
    M=cp.Variable((len(monos),len(monos)),symmetric=True)
    constM={}
    for a in range(len(monos)):
        for b in range(a,len(monos)):
            U=tuple(sorted(set(monos[a])|set(monos[b])))
            if U in Yset: cons.append(M[a,b]==y[Yset[U]])
            else: cons.append(M[a,b]==0)
    obj=cp.Maximize(sum(y[Yset[(i,)]] for i in range(n)))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        p=cp.Problem(obj,[M>>0]+cons)
        p.solve(solver=solver, verbose=False)
    return p.value,p.status,len(monos),idx

def cycle(n):
    return [(i,(i+1)%n) for i in range(n)]

if __name__ == "__main__":
    def cycle(n):
        return [(i, (i + 1) % n) for i in range(n)]
    for n in [5, 7]:
        val, st, m, v = lasserre2(n, cycle(n))
        print("C%d L2: %.12f status %s Msize %d vars %d" % (n, val, st, m, v), flush=True)
