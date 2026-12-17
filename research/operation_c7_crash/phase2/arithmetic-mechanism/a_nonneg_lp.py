import numpy as np, math, itertools
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack as spvstack
from arith_common import *
from q_lp_general import rhs_for
e1=2*math.cos(2*math.pi/7); e2=2*math.cos(4*math.pi/7)
def all_d(n): return [d for d in itertools.product(range(7),repeat=n) if any(d)]
def cos_coeff_all(n, reps):
    NR=len(reps); out=[]
    for d in all_d(n):
        v=np.zeros(9*NR)
        for i,xi in enumerate(reps):
            for ri,r in enumerate((1,2,4)):
                t=sum(r*xi[j]*d[j] for j in range(n))%7
                ct=math.cos(2*math.pi*t/7)
                v[9*i+3*ri]=ct; v[9*i+3*ri+1]=e1*ct; v[9*i+3*ri+2]=e2*ct
        out.append(v)
    return np.array(out)
def sig2(a,b,c): return (a-c,-c,b-c)
def sig4(a,b,c): return (a-b,c-b,-b)
def build(n):
    reps,Ds,rows,rhs=build_system(n)
    NR=len(reps); NV=9*NR; nD=len(Ds)
    Aeq=np.array(rows[:3*nD],dtype=float)
    Asum=np.zeros((3,NV))
    for i in range(NR):
        for r in range(3):
            for c in range(3): Asum[c,9*i+3*r+c]=1.0
    Aeq=np.vstack([Aeq,Asum])
    sym=[]
    for i in range(NR):
        base=9*i; a,b,c=base,base+1,base+2
        for tgt,fun in (([base+3,base+4,base+5],sig2),([base+6,base+7,base+8],sig4)):
            for outk in range(3):
                row=np.zeros(NV); row[tgt[outk]]=1.0
                row[a]-=fun(1,0,0)[outk]; row[b]-=fun(0,1,0)[outk]; row[c]-=fun(0,0,1)[outk]
                sym.append(row)
    Aeq=np.vstack([Aeq,np.array(sym)])
    nbeq=3*nD+3; beq0=rhs_for(n,nD,0).copy()
    return reps,Ds,Aeq,nbeq,cos_coeff_all(n,reps)

def run(n,M,use_a=True):
    reps,Ds,Aeq,nbeq,CV=build(n); NV=9*len(reps)
    beq=np.zeros(Aeq.shape[0])
    beq[:nbeq]=rhs_for(n,len(Ds),M)
    bub=[]; Aub=[]
    if use_a:
        # a(d)>=0: -CV x <= M^2 ; a(d)<=1: CV x <= 7^n M - M^2
        Aub.append(-CV); bub.append(np.full(len(CV),M*M))
        Aub.append(CV); bub.append(np.full(len(CV),7**n*M-M*M))
    Aub=np.vstack(Aub); bub=np.concatenate(bub)
    bounds=list(zip(np.full(NV,-2.0*M*M), np.full(NV,2.0*M*M)))
    res=linprog(np.zeros(NV), A_ub=csr_matrix(Aub), b_ub=bub, A_eq=csr_matrix(Aeq), b_eq=beq, bounds=bounds, method="highs")
    print("n",n,"M",M,"use_a",use_a,"->",res.status,res.message[:55],flush=True)
    return res

if __name__=="__main__":
    import sys
    w=sys.argv[1]
    if w=="all":
        print("n1"); [run(1,M) for M in (5,4,3)]
        print("n2"); [run(2,M) for M in (12,11,10)]
        print("n3"); [run(3,M) for M in (37,36,35,34,33)]
    elif w=="n1": [run(1,M) for M in (5,4,3)]
    elif w=="n2": [run(2,M) for M in (12,11,10)]
    elif w=="n3": [run(3,M) for M in (37,36,35,34,33)]