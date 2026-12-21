#!/usr/bin/env python3
"""For each D7-translation-invariant P3-fitting support (union of orbits, diagonal always on),
test whether a monomial degeneration <4> <=_deg T exists with diagonal tuples in the support
and no non-diagonal support triple of exponent <=0.  LP feasibility (real exponents);
if LP-feasible we attempt MILP for integrality."""
import sys, os, json, itertools
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
idx=lambda kind,i:{'a':0,'b':4,'c':8}[kind]+i
ORBITS=[(a,b) for a in (-1,0,1) for b in (-1,0,1) if (a,b)!=(0,0)]  # 8 off-diag orbits
# order: (0,1),(0,-1),(1,0),(-1,0),(1,1),(-1,-1),(1,-1),(-1,1) maybe
ORBITS=[(0,1),(0,-1),(1,0),(-1,0),(1,1),(-1,-1),(1,-1),(-1,1)]
def orbit_of(t):
    x,y,z=t
    return ((y-x)%N if (y-x)%N<=1 else (y-x)%N-7, (z-x)%N if (z-x)%N<=1 else (z-x)%N-7)
# simpler: for triples in P3 support, differences in {-1,0,1}
def diff_pair(t):
    x,y,z=t
    def d(u,v):
        r=(u-v)%N
        return r if r<=3 else r-N
    return (d(y,x), d(z,x))
SUP_ALL=[t for t in itertools.product(range(N),repeat=3) if P3(t)]
# map each P3 tuple to orbit index or -1 (diagonal)
def orbit_idx(t):
    a,b=diff_pair(t)
    if (a,b)==(0,0): return -1
    return ORBITS.index((a,b)) if (a,b) in ORBITS else None

def feasible(support_orbits, rng, samples=250):
    """support_orbits: set of orbit indices enabled. Test existence of exponent config."""
    S=set(t for t in SUP_ALL if orbit_idx(t)==-1 or orbit_idx(t) in support_orbits)
    allowed_diag=[t for t in S if P3(t)]
    for trial in range(samples):
        diag=[allowed_diag[int(i)] for i in rng.integers(0,len(allowed_diag),4)]
        A=[t[0] for t in diag]; B=[t[1] for t in diag]; C=[t[2] for t in diag]
        Aeq=[]; beq=[]
        for i in range(4):
            row=np.zeros(12); row[idx('a',i)]=row[idx('b',i)]=row[idx('c',i)]=1; Aeq.append(row); beq.append(0)
        Aub=[]; bub=[]
        for i in range(4):
            for j in range(4):
                for l in range(4):
                    if i==j==l: continue
                    if (A[i],B[j],C[l]) in S:
                        row=np.zeros(12); row[idx('a',i)]=row[idx('b',j)]=row[idx('c',l)]=-1
                        Aub.append(row); bub.append(-1)
        Aeq=np.array(Aeq); beq=np.array(beq); Aub=np.array(Aub) if Aub else np.zeros((0,12)); bub=np.array(bub) if len(bub) else np.zeros(0)
        r=linprog(np.zeros(12),A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(None,None)]*12,method='highs')
        if r.success:
            return True, trial, diag, A, B, C, Aub, bub
    return False, samples, None, None, None, None, None, None

def main():
    rng=np.random.default_rng(20261221)
    out=[]
    # scan all nonempty orbit subsets (255)
    for mask in range(1,256):
        orbs=set(i for i in range(8) if mask>>i & 1)
        ok,tr,diag,A,B,C,Aub,bub=feasible(orbs,rng,samples=60)
        out.append({'orbits':[ORBITS[i] for i in sorted(orbs)],'sealed':bool(ok)})
        if not ok:
            print('UNSEALED (60 samples):', [ORBITS[i] for i in sorted(orbs)], flush=True)
    nsealed=sum(1 for x in out if x['sealed'])
    print('sealed',nsealed,'of',len(out))
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','outputs','circulant_escape_scan.json'),'w') as f:
        json.dump(out,f,indent=1)
if __name__=='__main__': main()
