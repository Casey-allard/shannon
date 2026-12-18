import itertools, numpy as np, time
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
from collections import defaultdict

Q=7
allt=list(itertools.product(range(Q),repeat=3))
absv=lambda t: tuple(sorted(min(x,Q-x) for x in t))
types=sorted(set(absv(t) for t in allt)); tidx={t:i for i,t in enumerate(types)}
tmembers=defaultdict(list)
for t in allt: tmembers[absv(t)].append(t)

# B3 group (perms x sign flips)
perms=list(itertools.permutations(range(3)))
signs=list(itertools.product([1,-1],repeat=3))
B3=[(p,s) for p in perms for s in signs]
def b3(g,v):
    p,s=g; return tuple((s[i]*v[p[i]])%Q for i in range(3))

def T_swap(de): d,e=de; return (e,d)
def T_rot(de): d,e=de; return (tuple((-x)%Q for x in d), tuple((x-y)%Q for x,y in zip(e,d)))
def T_neg(de): d,e=de; return (tuple((-x)%Q for x in d), tuple((-x)%Q for x in e))

# generate orbit of pair under H = B3 + triangle sym: use BFS with all B3 + T generators
def orbH(p):
    S={p}; st=[p]
    while st:
        x=st.pop()
        cand=[T_swap(x),T_rot(x),T_neg(x)]
        for g in B3: cand.append((b3(g,x[0]),b3(g,x[1])))
        for y in cand:
            if y not in S: S.add(y); st.append(y)
    return S

Hid={}; Horbits=[]
for p in itertools.product(allt,repeat=2):
    if p in Hid: continue
    o=orbH(p); hid=len(Horbits); Horbits.append(o)
    for x in o: Hid[x]=hid
print("H orbits of pairs:",len(Horbits),flush=True)

# zero status of orbits
inB=lambda t: all(x in (0,1,Q-1) for x in t)
def iszero(d,e):
    z=lambda v: inB(v) and any(x!=0 for x in v)
    return z(d) or z(e) or z(tuple((a-b)%Q for a,b in zip(e,d)))
zstat=[iszero(*next(iter(o))) for o in Horbits]
nz=[i for i in range(len(Horbits)) if not zstat[i]]
print("nz H orbits",len(nz))
hid2var={h:i for i,h in enumerate(nz)}

# load symmetric N
f35={(0,0,0):35,(0,0,1):0,(0,0,2):11,(0,0,3):6,(0,1,1):0,(0,1,2):6,(0,1,3):1,(0,2,2):6,(0,2,3):3,(0,3,3):2,(1,1,1):0,(1,1,2):2,(1,1,3):3,(1,2,2):4,(1,2,3):5,(1,3,3):4,(2,2,2):6,(2,2,3):1,(2,3,3):4,(3,3,3):4}
f34={(0,0,0):34,(0,0,1):0,(0,0,2):12,(0,0,3):1,(0,1,1):0,(0,1,2):4,(0,1,3):3,(0,2,2):6,(0,2,3):2,(0,3,3):5,(1,1,1):0,(1,1,2):3,(1,1,3):3,(1,2,2):4,(1,2,3):4,(1,3,3):2,(2,2,2):4,(2,2,3):2,(2,3,3):5,(3,3,3):2}

def build(f):
    M=f[(0,0,0)]
    Nof={t:f[absv(t)] for t in allt}
    rows=[];cols=[];vals=[];rhs=[];r=0
    def addrow(c,b):
        nonlocal r
        for k,v in c.items(): rows.append(r);cols.append(k);vals.append(v)
        rhs.append(b); r+=1
    Nv=len(nz)
    # marginal per d-type representative: sum_e N3(d,e) = M N(d)
    for ti,t in enumerate(types):
        d=next(iter(tmembers[t]))
        c=defaultdict(float)
        for e in allt:
            h=Hid[(d,e)]
            if h in hid2var: c[hid2var[h]]+=1.0
        addrow(c, float(M*Nof[d]))
    # diagonal constraints N3(d,0)=N(d), N3(d,d)=N(d)
    for ti,t in enumerate(types):
        if t==(0,0,0): continue
        d=next(iter(tmembers[t]))
        for e in ((0,0,0), d):
            h=Hid[(d,e)]
            if h in hid2var:
                addrow({hid2var[h]:1.0}, float(Nof[d]))
    Aeq=csr_matrix((vals,(rows,cols)),shape=(r,Nv))
    beq=np.array(rhs,float)
    return Aeq,beq,Nv

if __name__=="__main__":
    for name,f in [("f35",f35),("f34",f34)]:
        Aeq,beq,Nv=build(f)
        print(name,"rows",Aeq.shape,flush=True)
        t0=time.time()
        res=linprog(np.zeros(Nv), A_eq=Aeq, b_eq=beq, bounds=[(0,None)]*Nv, method="highs")
        print(" real LP",res.status,res.message[:80],round(time.time()-t0,1),flush=True)
    # MILP integer feasibility for f35
    Aeq,beq,Nv=build(f35)
    ub=np.full(Nv, 35.0)
    t0=time.time()
    res=milp(np.zeros(Nv), integrality=np.ones(Nv), bounds=Bounds(np.zeros(Nv),ub), constraints=LinearConstraint(Aeq,beq,beq), options={"time_limit":240})
    print("MILP f35 N3 int status",res.status,str(res.message)[:120],round(time.time()-t0,1),flush=True)
    if res.x is not None:
        x=np.round(res.x).astype(int); print(" sum",x.sum(),"max",x.max(),"frac",np.abs(res.x-x).max())
        np.save("N3_sym35_int.npy",x)
        import json; json.dump({"nz_orbits":nz,"x":x.tolist()},open("N3_sym35_int.json","w"))
