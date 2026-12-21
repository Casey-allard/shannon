"""Delsarte LP with INTEGER inner-distribution orbit sums for Q^2.

Let C be a code of size M in Q=Q_(1,2,3) squared. b_g=|C cap (C+g)| are integers
with b_0=M, b_g=0 for forbidden (edge) g, sum_g b_g=M^2, and b is positive
definite (Fourier bhat >=0).  Averaging over the linear automorphism group
L=(C6xC6)⋊S2 of Q^2 (order 72) gives an L-invariant nonnegative-definite
distribution with orbit sums B_O = sum_{g in O} b_g integers >=0.  Thus any
code of size M gives an integer solution of the following MILP:
   B_O >=0 integer, B_{O_forbidden}=0, B_{O0}=M, sum_O B_O=M^2,
   sum_O B_O K_O(a) >=0 for all dual character reps a,
where K_O(a)= (1/|O|) sum_{g in O} cos(2*pi*(a.g)/7).
If infeasible for M, then alpha(Q^2) < M.  This is a necessary condition only.
"""
import itertools, json, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp

def build_L():
    # stabilizer of S_H for H=(1,2,3), from lead phase2: order 6 matrices
    mats=[(0,2,6,3),(0,5,1,4),(1,0,0,1),(2,1,3,0),(5,6,4,0),(6,0,0,6)]
    # 4x4 block matrices: diag(M1,M2) and swap of two 2x2 blocks
    L=[]
    for A in mats:
        for B in mats:
            M=np.zeros((4,4),dtype=int); M[:2,:2]=np.array(A).reshape(2,2); M[2:,2:]=np.array(B).reshape(2,2)
            L.append(M%7)
            # swap blocks: g=(x,y)->(y,x) composed with (A,B)
            Ms=np.zeros((4,4),dtype=int); Ms[:2,:2]=np.array(B).reshape(2,2); Ms[2:,2:]=np.array(A).reshape(2,2)
            # swap coordinates: (x,y)->(y,x): matrix P; then (A on first?, B on second?) composition
            P=np.zeros((4,4),dtype=int); P[0,2]=P[1,3]=P[2,0]=P[3,1]=1
            # all products B_block * P
            L.append((Ms@P)%7)
    # unique
    uniq=[]
    seen=set()
    for M in L:
        t=tuple(int(x) for x in M.flatten())
        if t not in seen: seen.add(t); uniq.append(M)
    return uniq

def orbits(elements, action):
    # elements: list of tuples; action: function tuple->tuple
    idx={e:i for i,e in enumerate(elements)}
    parent=list(range(len(elements)))
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]]; x=parent[x]
        return x
    def union(a,b):
        ra,rb=find(a),find(b)
        if ra!=rb: parent[rb]=ra
    for i,e in enumerate(elements):
        for M in action:
            union(i, idx[apply(M,e)])
    groups={}
    for i,e in enumerate(elements):
        groups.setdefault(find(i),[]).append(e)
    return list(groups.values())

def apply(M,g):
    return tuple(int(sum(int(M[i,j])*g[j] for j in range(4))%7) for i in range(4))

def build_orbits():
    G=list(itertools.product(range(7),repeat=4))
    L=build_L(); print("|L|",len(L),flush=True)
    orbG=orbits(G,L)
    # dual action a -> M^T a
    Ldual=[M.T%7 for M in L]
    orbA=orbits(G,Ldual)
    print("num orbits G",len(orbG),"num dual orbits",len(orbA),"sizes",sorted([len(o) for o in orbG])[:10],flush=True)
    return L,orbG,orbA

def main():
    L,orbG,orbA=build_orbits()
    # Q connection set T=(S0)^2\{0}, S0=S union {0}; S from conn
    B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
    H=(1,2,3)
    def qrep(v):
        v0=v[0]%7; return ((v[1]-v0*H[1])%7,(v[2]-v0*H[2])%7)
    S=sorted(set(qrep(x) for x in B3)); S0=[(0,0)]+S
    T=set()
    for a in S0:
        for b in S0:
            if a==(0,0) and b==(0,0): continue
            T.add((a[0],a[1],b[0],b[1]))
    T=set(tuple(x%7 for x in t) for t in T)
    assert len(T)==728
    zero=(0,0,0,0)
    # classify orbits: forbidden if orbit subset T; orbit zero separate
    orb_info=[]
    for O in orbG:
        o0=tuple(O[0])
        if o0==zero: kind="zero"
        elif o0 in T: kind="forbidden"
        else: kind="allowed"
        orb_info.append((kind,O))
    print("orbit kinds", {k:sum(1 for kk,_ in orb_info if kk==k) for k in ["zero","forbidden","allowed"]},flush=True)
    # Fourier kernels: for each dual rep a, K_O(a)
    reps=[O[0] for O in orbA]
    Om=[O for _,O in orb_info]
    K=np.zeros((len(reps),len(Om)))
    for ia,a in enumerate(reps):
        for io,O in enumerate(Om):
            s=0.0
            for g in O:
                s+=np.cos(2*np.pi*sum(a[i]*g[i] for i in range(4))/7)
            K[ia,io]=s/len(O)
    # variables: all orbits (fix zero and forbidden to 0 through bounds); simpler only allowed + zero
    var_idx=[io for io,(kind,O) in enumerate(orb_info) if kind in ("zero","allowed")]
    nv=len(var_idx)
    print("MILP vars",nv,flush=True)
    # base constraints: sum B = M^2, sum_{zero} B = M (only one zero orbit variable index iz)
    iz=[k for k,io in enumerate(var_idx) if orb_info[io][0]=="zero"][0]
    res={}
    for M in [27,26,25,24,23,22,21]:
        A_ub=[]; b_ub=[]
        # Fourier >=0 -> -sum K B <=0 for each dual rep (skip a=0: sum = M^2>0)
        for ia,a in enumerate(reps):
            if a==zero: continue
            row=[-K[ia,io] for io in var_idx]
            A_ub.append(row); b_ub.append(0.0)
        # equality sum B = M^2
        A_eq=[[1.0]*nv]; b_eq=[float(M*M)]
        # fix zero orbit B0=M via bounds
        lb=[0.0]*nv; ub=[float(M*M)]*nv
        lb[iz]=M; ub[iz]=M
        # integrality
        cons=[LinearConstraint(np.array(A_ub), -np.inf, np.array(b_ub)),
              LinearConstraint(np.array(A_eq), np.array(b_eq), np.array(b_eq))]
        t=time.time()
        r=milp(c=np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(lb,ub), constraints=cons,
               options={"time_limit":120, "presolve":True})
        dt=time.time()-t
        print("M",M,"status",r.status,r.message,"time",round(dt,2),flush=True)
        res[M]={"status":int(r.status),"message":str(r.message),"time":dt}
        if r.status==0:
            res[M]["feasible"]=True; res[M]["B"]=[r.x[k] for k in range(nv)]
            break
        elif r.status==2:
            res[M]["feasible"]=False
        # otherwise unknown
        with open('outputs/delsarte_integer_Q2.json','w') as f: json.dump(res,f,indent=1)
    with open('outputs/delsarte_integer_Q2.json','w') as f: json.dump(res,f,indent=1)

if __name__=="__main__":
    main()
