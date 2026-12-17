import itertools, numpy as np, time
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from collections import defaultdict

Q=7; n=3
allt=list(itertools.product(range(Q),repeat=n))
inB=lambda t: all(x in (0,1,Q-1) for x in t)
Dall=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in Dall:
    if t in seen: continue
    neg=tuple((-x)%Q for x in t); reps.append(t); seen.add(t); seen.add(neg)
assert len(reps)==158

def apply_swap(de):
    d,e=de; return (e,d)
def apply_rot(de):
    d,e=de; return (tuple((-x)%Q for x in d), tuple((x-y)%Q for x,y in zip(e,d)))
def apply_neg(de):
    d,e=de; return (tuple((-x)%Q for x in d), tuple((-x)%Q for x in e))
def orbit(de):
    S={de}; stack=[de]
    while stack:
        x=stack.pop()
        for y in (apply_swap(x), apply_rot(x), apply_neg(x)):
            if y not in S: S.add(y); stack.append(y)
    return S

pairs=[(d,e) for d in allt for e in allt]
orbit_id={}; orbits=[]
for p in pairs:
    if p in orbit_id: continue
    o=orbit(p); oid=len(orbits); orbits.append(o)
    for x in o: orbit_id[x]=oid
print("num orbits total",len(orbits),flush=True)

def iszero(d,e):
    z=lambda v: inB(v) and any(x!=0 for x in v)
    ed=tuple((x-y)%Q for x,y in zip(e,d))
    return z(d) or z(e) or z(ed)

orb_zero=[]; orb_nonzero=[]
for oid,o in enumerate(orbits):
    d,e=next(iter(o))
    (orb_zero if iszero(d,e) else orb_nonzero).append(oid)
print("zero orbits",len(orb_zero),"nonzero",len(orb_nonzero),flush=True)
for oid,o in enumerate(orbits):
    zs={iszero(*x) for x in o}
    assert len(zs)==1

var_of={oid:i for i,oid in enumerate(orb_nonzero)}
nz=len(orb_nonzero)
repidx={}
for j,t in enumerate(reps):
    repidx[t]=j; repidx[tuple((-x)%Q for x in t)]=j

def build(M, include_hat=True):
    rows=[]; cols=[]; vals=[]; rhs=[]
    r=0
    def addrow(coeffs, b):
        nonlocal r
        for c,v in coeffs.items(): rows.append(r); cols.append(c); vals.append(v)
        rhs.append(b); r+=1
    Nv=158; nvar=Nv+nz
    for d in allt:
        c=defaultdict(float)
        for e in allt:
            oid=orbit_id[(d,e)]
            if oid in var_of: c[Nv+var_of[oid]]+=1.0
        if d==(0,0,0):
            addrow(c, M*M)
        elif d in repidx:
            c[repidx[d]]+=-M
            addrow(c, 0)
        else:
            addrow(c,0)
    # IDel2 sum rule: sum_{d != 0} N(d) = M^2 - M  (i.e. total sum = M^2)
    c=defaultdict(float)
    for j,t in enumerate(reps): c[j]+=2.0
    addrow(c, M*M - M)
    for d in allt:
        if d==(0,0,0): continue
        for e in ((0,0,0), d):
            oid=orbit_id[(d,e)]
            if oid in var_of:
                c={Nv+var_of[oid]:1.0}
                if d in repidx: c[repidx[d]]=-1.0
                addrow(c,0)
    Aeq=csr_matrix((vals,(rows,cols)),shape=(r,nvar))
    beq=np.array(rhs,float)
    if include_hat:
        Ahat=np.zeros((343,158))
        for rr,xi in enumerate(allt):
            for j,t in enumerate(reps):
                v=sum(xi[k]*t[k] for k in range(3))%Q
                Ahat[rr,j]=2*np.cos(2*np.pi*v/Q)
        Aub=csr_matrix(np.hstack([-Ahat, np.zeros((343,nz))]))
        bub=np.full(343,float(M))
    else:
        Aub=None; bub=None
    bounds=[(0,None)]*Nv+[(0,None)]*nz
    return Aeq,beq,Aub,bub,bounds

if __name__=="__main__":
    for M in (34,35,36,37):
        t0=time.time()
        Aeq,beq,Aub,bub,bounds=build(M)
        print("build",Aeq.shape,round(time.time()-t0,1),flush=True)
        res=linprog(np.zeros(Aeq.shape[1]), A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method="highs")
        print("M",M,"status",res.status,res.message[:120],"time",round(time.time()-t0,1),flush=True)