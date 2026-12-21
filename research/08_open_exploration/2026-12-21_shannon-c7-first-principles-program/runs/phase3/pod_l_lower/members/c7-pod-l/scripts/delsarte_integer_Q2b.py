"""Parity-strengthened Delsarte integer feasibility for Q^2.

Since -I is in L=(C6xC6)⋊S2, every nonzero L-orbit is negation-invariant.
For a code C, b_g=|C cap (C+g)| is symmetric and b_{-g}=b_g, so B_O=sum_{g in O} b_g
is EVEN for every nonzero orbit (and b_0=M). Write B_O=2 C_O.
Any code of size M yields integers C_O>=0 (45 allowed orbits) with
   sum C_O = M(M-1)/2,
   M + 2 sum_O C_O K_O(a) >= 0  for all dual character reps a.
Infeasibility for M proves alpha(Q^2)<M.
"""
import itertools, json, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

def build_L():
    mats=[(0,2,6,3),(0,5,1,4),(1,0,0,1),(2,1,3,0),(5,6,4,0),(6,0,0,6)]
    L=[]
    for A in mats:
        for B in mats:
            M=np.zeros((4,4),dtype=int); M[:2,:2]=np.array(A).reshape(2,2); M[2:,2:]=np.array(B).reshape(2,2)
            L.append(M%7)
            P=np.zeros((4,4),dtype=int); P[0,2]=P[1,3]=P[2,0]=P[3,1]=1
            Ms=np.zeros((4,4),dtype=int); Ms[:2,:2]=np.array(B).reshape(2,2); Ms[2:,2:]=np.array(A).reshape(2,2)
            L.append((Ms@P)%7)
    uniq=[]; seen=set()
    for M in L:
        t=tuple(int(x) for x in M.flatten())
        if t not in seen: seen.add(t); uniq.append(M)
    return uniq

def apply(M,g): return tuple(int(sum(int(M[i,j])*g[j] for j in range(4))%7) for i in range(4))

def orbits(elements, action):
    idx={e:i for i,e in enumerate(elements)}; parent=list(range(len(elements)))
    def find(x):
        while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
        return x
    for i,e in enumerate(elements):
        for M in action:
            a=idx[apply(M,e)]; ra,rb=find(i),find(a)
            if ra!=rb: parent[rb]=ra
    groups={}
    for i,e in enumerate(elements): groups.setdefault(find(i),[]).append(e)
    return list(groups.values())

def main():
    G=list(itertools.product(range(7),repeat=4)); L=build_L()
    orbG=orbits(G,L); orbA=orbits(G,[M.T%7 for M in L])
    zero=(0,0,0,0)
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
    allowed=[O for O in orbG if O[0]!=zero and O[0] not in T]
    reps=[O[0] for O in orbA]
    print("orbits G/A",len(orbG),len(orbA),"allowed orbits",len(allowed),flush=True)
    # verify all allowed orbits negation-invariant
    allowed_sets=[set(O) for O in allowed]
    assert all(set((-g[0]%7,-g[1]%7,-g[2]%7,-g[3]%7) for g in O)==set(O) for O in allowed)
    K=np.zeros((len(reps),len(allowed)))
    for ia,a in enumerate(reps):
        for io,O in enumerate(allowed):
            K[ia,io]=sum(np.cos(2*np.pi*sum(a[i]*g[i] for i in range(4))/7) for g in O)/len(O)
    res={}
    for M in [27,26,25,24,23,22,21,20]:
        rhs=M*(M-1)//2
        A_ub=[]; b_ub=[]
        for ia,a in enumerate(reps):
            if a==zero: continue
            A_ub.append([-2*K[ia,io] for io in range(len(allowed))]); b_ub.append(float(M))
        A_eq=[[1.0]*len(allowed)]; b_eq=[float(rhs)]
        lb=[0.0]*len(allowed); ub=[float(rhs)]*len(allowed)
        cons=[LinearConstraint(np.array(A_ub),-np.inf,np.array(b_ub)),
              LinearConstraint(np.array(A_eq),np.array(b_eq),np.array(b_eq))]
        t=time.time(); r=milp(c=np.zeros(len(allowed)),integrality=np.ones(len(allowed)),bounds=Bounds(lb,ub),constraints=cons,options={"time_limit":60})
        dt=time.time()-t
        # determine feasible: status0 = optimal (feasible); status2 = infeasible; status1 time limit
        feasible = (r.status==0)
        print("M",M,"rhs",rhs,"status",r.status,r.message,"feasible",feasible,"time",round(dt,2),flush=True)
        res[M]={"status":int(r.status),"message":str(r.message),"feasible":bool(feasible),"rhs":rhs,"time":dt}
        if r.status==0 and r.x is not None:
            res[M]["C"]=[float(v) for v in r.x]
            # verify solution
            C=np.array(r.x); div=abs(A_eq[0]@C-rhs); fou=min((M+2*(np.array(A_ub[i])@C)*-1) for i in range(len(A_ub)))
            res[M]["verify_sum"]=float(div); res[M]["min_fourier"]=float(fou)
        with open('outputs/delsarte_integer_Q2b.json','w') as f: json.dump(res,f,indent=1)
        if feasible:
            # continue to smaller M? if M feasible cannot infer lower M; but feasibility is monotone? not necessarily; stop once feasible at largest M.
            break
    with open('outputs/delsarte_integer_Q2b.json','w') as f: json.dump(res,f,indent=1)
if __name__=="__main__": main()
