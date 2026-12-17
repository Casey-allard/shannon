import itertools, math, json, numpy as np

# e-basis multiplication matrices for elements a+b*e1+c*e2, e1=2cos(2pi/7), e2=2cos(4pi/7)
# e1^2=2+e2 ; e2^2=1-e1-e2 ; e1e2=-1-e2
def mulmat(mu):
    p,q,r=mu
    return [[p, -r+2*q, -q+r],[q, p, -r],[r, q-r, p-q-r]]
def mvec(M,v):
    return tuple(sum(M[i][j]*v[j] for j in range(3)) for i in range(3))
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]

def neg(v): return tuple((-x)%7 for x in v)
def canon_class(v): return min(v, neg(v))
def orbit_reps(n=3):
    # Galois orbits on classes mod +-: action xi -> 2 xi
    seen=set(); reps=[]
    for v in itertools.product(range(7),repeat=n):
        if all(x==0 for x in v): continue
        c=canon_class(v)
        if c in seen: continue
        orb={canon_class(tuple((2**k * c[i])%7 for i in range(n))) for k in range(3)}
        orb.add(c)
        # ensure full membership closure
        seen |= orb
        reps.append(min(orb))
    return sorted(reps)

def all_classes(n=3):
    S=set()
    for v in itertools.product(range(7),repeat=n):
        if all(x==0 for x in v): continue
        S.add(canon_class(v))
    return S

def D_classes(n=3):
    # sign reps of D={-1,0,1}^n \ {0}
    S=[]
    for v in itertools.product([0,1,6],repeat=n):
        if all(x==0 for x in v): continue
        c=canon_class(v)
        if c not in S: S.append(c)
    return S

def build_system(n=3):
    reps=orbit_reps(n); Ds=D_classes(n)
    # map each class in each orbit to (orbit index, r in {1,2,4})
    idx={}
    for i,xi in enumerate(reps):
        for r in (1,2,4):
            c=canon_class(tuple((r*xi[j])%7 for j in range(n)))
            idx[c]=(i,r)
    assert len(idx)==len(all_classes(n)), (len(idx),len(all_classes(n)))
    # constraint rows: for each d, for each e-coord: sum_i sum_r e-coord of (X_{i,r} * V[r xi . d]) = -2M^2 delta_coord0
    rows=[]; rhs=[]
    for d in Ds:
        Ms=[]
        for i,xi in enumerate(reps):
            for r in (1,2,4):
                t=(r*sum(xi[j]*d[j] for j in range(n)))%7
                Ms.append(mulmat(V[t]))
        for comp in range(3):
            row=[]
            for Mi in Ms:
                row += list(Mi[comp])
            rows.append(row)
            rhs.append(0)  # -2M^2 only for comp 0, added per M later
    # sum rule
    for comp in range(3):
        row=[]
        for i in range(len(reps)):
            for r in range(3):
                row += [1 if comp==0 else 0] if r==0 else [0,0,0]
        rows.append(row); rhs.append(0)
    return reps, Ds, rows, rhs

if __name__=="__main__":
    reps,Ds,rows,rhs=build_system(3)
    print("n=3: orbits",len(reps),"D reps",len(Ds),"rows",len(rows))
    print("reps:",reps[:10])
    # W-orbits on orbits: W = sign flips (per coord) x S_3
    from itertools import permutations, product
    orb_of={c:i for i,c in enumerate(reps)}
    def canon_orbit(v):
        c=canon_class(v)
        for k in range(3):
            c=min(c, canon_class(tuple((2**k*x)%7 for x in c)))
        return c
    parent=list(range(len(reps)))
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    def union(a,b):
        a=find(a); b=find(b)
        if a!=b: parent[b]=a
    for i,xi in enumerate(reps):
        for sg in product([1,-1],repeat=3):
            for pm in permutations(range(3)):
                w=tuple((sg[j]*xi[pm[j]])%7 for j in range(3))
                c=canon_orbit(w)
                union(i, orb_of[c])
    from collections import defaultdict
    groups=defaultdict(list)
    for i in range(len(reps)): groups[find(i)].append(i)
    print("W-orbits on 57 Galois orbits:", len(groups), [len(v) for v in groups.values()])
    # distinct triple count etc from files
    for M in (10,11,34,35,36):
        T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
        # X1 = first 3 coords; lambda = X/2; min positive |z|^2
        X1=T[:,0:3]
        # e1 = sum of three blocks first coord? compute e1 = sum X1..X4 = sum all 9 components interpret: e1_X= X1+X2+X4 coordinates: sum of all 9 numbers is coefficient of 1? hmm
        print("M",M,"T",T.shape,"min X1coord-ish",X1.min(), "min positive first-coord", X1[X1[:,0]>0][:,0].min() if (X1[:,0]>0).any() else None)
    print("sample triple", T[0])