import itertools, math, numpy as np
from collections import defaultdict
q=7
# exact e-basis: numbers in Q(zeta)^+ as (a,b,c): a + b*(2c1) + c*(2c2), c1=cos(2pi/7), c2=cos(4pi/7)
# 2cos(2pi m/7) e-vectors:
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]
assert all(abs((V[m][0]+V[m][1]*2*math.cos(2*math.pi/7)+V[m][2]*2*math.cos(4*math.pi/7))-2*math.cos(2*math.pi*m/7))<1e-12 for m in range(7))

def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1:
            yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])

def evec_from_counts(nn):
    # 2|z|^2 = sum_m w_m * 2cos(2pi m/7), w_m = sum_a nn[a] nn[(a+m)%7]
    out=[0,0,0]
    for m in range(7):
        w=sum(nn[a]*nn[(a+m)%7] for a in range(7))
        for k in range(3): out[k]+=w*V[m][k]
    return tuple(out)

def triple_set(M):
    S=set()
    for nn in comps(M):
        t=tuple(evec_from_counts(tuple(nn[(k*a)%7] for a in range(7))) for k in (1,2,4))
        S.add(t)
    return sorted(S)

for M in (10,11):
    T=triple_set(M)
    print("M",M,"#exact triples",len(T))
    # sanity: value from evec
    def val(v): return v[0]+v[1]*2*math.cos(2*math.pi/7)+v[2]*2*math.cos(4*math.pi/7)
    import random
    ok=all(abs(val(t[0])+val(t[1])+val(t[2]) - round(val(t[0])+val(t[1])+val(t[2])))<1e-8 for t in T)
    print("  e1 integrality ok",ok)
    if M==11:
        # classes: reps of P^1(F7): (1,0),(0,1),(1,k) k=0..5 -> careful: (1,0),(0,1),(1,1)..(1,6)
        reps=[]
        seen=set()
        for xi in itertools.product(range(7),repeat=2):
            if xi==(0,0): continue
            orb={tuple((k*a)%7 for a in xi) for k in range(1,7)}
            if xi not in seen:
                reps.append(xi); seen|=orb
        print("reps",reps,len(reps))
        # contribution tensor: for each class i and d in D_reps, coeff vector for (x,y,w) via V
        Ds=[(1,0),(0,1),(1,1),(1,6)]
        # build for each class i: 4x3 ints multipliers for X,Y,W: sum V[m_i(d)*r] . X^{(r)}
        for i,xi in enumerate(reps):
            print("class",i,xi,[ [ (sum(xi[k]*d[k] for k in range(2))%7)*r%7 for r in (1,2,4)] for d in Ds])
        # count how many distinct equation-coefficient rows exist: (d,component)
        print("sanity RHS", -2*M*M)
