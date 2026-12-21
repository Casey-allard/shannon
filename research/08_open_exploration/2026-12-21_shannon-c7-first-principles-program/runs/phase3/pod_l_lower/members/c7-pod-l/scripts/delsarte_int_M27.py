"""M=27 parity Delsarte integer feasibility with per-orbit upper bounds C_O <= |O|*M/2."""
import itertools, json, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

def build_L():
    mats=[(0,2,6,3),(0,5,1,4),(1,0,0,1),(2,1,3,0),(5,6,4,0),(6,0,0,6)]
    L=[]
    for A in mats:
        for B in mats:
            M=np.zeros((4,4),dtype=int); M[:2,:2]=np.array(A).reshape(2,2); M[2:,2:]=np.array(B).reshape(2,2); L.append(M%7)
            P=np.zeros((4,4),dtype=int); P[0,2]=P[1,3]=P[2,0]=P[3,1]=1
            Ms=np.zeros((4,4),dtype=int); Ms[:2,:2]=np.array(B).reshape(2,2); Ms[2:,2:]=np.array(A).reshape(2,2); L.append((Ms@P)%7)
    uniq=[];seen=set()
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
def main(M=27,tlim=240):
    G=list(itertools.product(range(7),repeat=4)); L=build_L()
    orbG=orbits(G,L); orbA=orbits(G,[M.T%7 for M in L]); zero=(0,0,0,0)
    B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
    H=(1,2,3)
    def qrep(v):
        v0=v[0]%7; return ((v[1]-v0*H[1])%7,(v[2]-v0*H[2])%7)
    S=sorted(set(qrep(x) for x in B3)); S0=[(0,0)]+S
    T=set((a[0],a[1],b[0],b[1]) for a in S0 for b in S0 if not (a==(0,0) and b==(0,0)))
    T=set(tuple(x%7 for x in t) for t in T)
    allowed=[O for O in orbG if O[0]!=zero and O[0] not in T]; reps=[O[0] for O in orbA]
    K=np.array([[sum(np.cos(2*np.pi*sum(a[i]*g[i] for i in range(4))/7) for g in O)/len(O) for O in allowed] for a in reps])
    rhs=M*(M-1)//2; nv=len(allowed)
    A=[]; b=[]
    for ia,a in enumerate(reps):
        if a==zero: continue
        A.append([-2*K[ia,io] for io in range(nv)]); b.append(float(M))
    Aeq=[[1.0]*nv]; beq=[float(rhs)]
    ub=[min(rhs, len(O)*M//2) for O in allowed]  # C_O <= |O|*M/2, integer
    lb=[0]*nv
    # also C_O <= rhs
    cons=[LinearConstraint(np.array(A),-np.inf,np.array(b)), LinearConstraint(np.array(Aeq),beq,beq)]
    t=time.time()
    r=milp(c=np.zeros(nv),integrality=np.ones(nv),bounds=Bounds(lb,ub),constraints=cons,options={"time_limit":tlim})
    dt=time.time()-t
    out={"M":M,"tlim":tlim,"status":int(r.status),"message":str(r.message),"time":dt,"rhs":rhs,"ub_minmax":[min(ub),max(ub)],"nv":nv}
    if r.x is not None:
        C=np.array(r.x); out["C"]=[float(v) for v in C]
        out["sum_err"]=float(abs(C.sum()-rhs))
        out["min_fourier"]=float(min(M+2*(np.array(row)@C)*-1*-1 for row in A)) if False else None
        # min over constraints: M +2 K·C; A row is -2K; A@C <= M -> M - (A@C) = M+2K·C
        out["min_fourier"]=float(np.min(np.array(b)-np.array(A)@C))
    print(json.dumps(out),flush=True)
    with open(f'outputs/delsarte_int_M{M}.json','w') as f: json.dump(out,f,indent=1)
if __name__=="__main__": main(int(sys.argv[1]) if len(sys.argv)>1 else 27,int(sys.argv[2]) if len(sys.argv)>2 else 240)
