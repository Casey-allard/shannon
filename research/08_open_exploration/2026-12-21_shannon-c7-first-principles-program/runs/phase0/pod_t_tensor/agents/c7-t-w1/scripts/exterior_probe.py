#!/usr/bin/env python3
"""c7-t-w1: probe Appendix B (scored exterior powers) as a non-cut geometric
spectral point for C7 sound tensors.

We build the rank-1 exterior-power sectors (partition tensors)
   T_n(k) in tensor_i wedge^{k_i} K^n,  sum k_i = n,
compute their exact flattening ranks, test the necessary cut-rank conditions
for dominating a sound C7-fitting 3-tensor, and evaluate the Theorem B.1
upper bound on the sector spectral values by the Legendre dual
   P_x(T_n(k)) <= n * inf_t [ E max_i(t_i + x_i.Z) - t.k/n ],
with Z the rotationally invariant logistic random vector of Thm B.1.
The expectations are estimated by a binary64 Monte-Carlo diagnostic (NOT a
certified interval); the rank/flattening computations are exact.

Outputs ../outputs/exterior_probe.json and ../outputs/exterior_probe.log
"""
import sys, os, math, json, itertools, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
from math import factorial, comb
import numpy as np
from scipy.optimize import minimize
import lib_exact as L

OUT = os.path.join(HERE, "..", "outputs")

def perm_sign(seq):
    # parity of a permutation of 0..n-1
    n=len(seq); seen=[False]*n; s=1
    for i in range(n):
        if not seen[i]:
            j=i; c=0
            while not seen[j]:
                seen[j]=True; j=seq[j]; c+=1
            if c%2==0: s=-s
    return s

def partition_tensor_rank1(n,k):
    """Rank-1 exterior power sector T_n(k), s=len(k), sum k_i = n.
    Basis of leg i: k_i-subsets of [n] (bitmasks in lex order).  Coefficient for
    a tuple of disjoint subsets partitioning [n] is the sign of the permutation
    of colors read in lex order (i,j)."""
    s=len(k)
    bases=[]
    for ki in k:
        bases.append([sum(1<<j for j in jj) for jj in itertools.combinations(range(n),ki)])
    pos=[{b:b_ for b_,b in enumerate(bs)} for bs in bases]
    T={}
    rem=(1<<n)-1
    def rec(i,rem,idxs,seq):
        if i==s:
            if rem==0:
                T[tuple(idxs)]=Fraction(perm_sign(seq))
            return
        bs=bases[i]
        remset=[j for j in range(n) if (rem>>j)&1]
        for jj in itertools.combinations(remset,k[i]):
            b=sum(1<<j for j in jj)
            rec(i+1, rem^b, idxs+[pos[i][b]], seq+sorted(jj))
    rec(0,rem,[],[])
    return T,k,bases

def rank_formula(n,k,S):
    """Rank formula for partition tensor T_n(k) across cut S|Sc."""
    s=len(k); K=sum(k[i] for i in S)
    num=factorial(n)
    den=factorial(n-K)
    for i in S: den*=factorial(k[i])
    return num//den

def main():
    out={}
    t0=time.time()
    sectors=[(4,(2,1,1)),(5,(2,2,1)),(5,(3,1,1)),(6,(2,2,2)),(6,(3,2,1)),(6,(4,1,1))]
    rank_info={}
    for n,k in sectors:
        T,k2,bases=partition_tensor_rank1(n,k)
        dims=[len(b) for b in bases]
        ranks={}
        for S in L.cut_list(3):
            Sc=tuple(i for i in range(3) if i not in S)
            rows=list(itertools.product(*[range(dims[i]) for i in S]))
            cols=list(itertools.product(*[range(dims[i]) for i in Sc]))
            rpos={r:i for i,r in enumerate(rows)}; cpos={c:j for j,c in enumerate(cols)}
            M=[[Fraction(0)]*len(cols) for _ in rows]
            for idx,val in T.items():
                r=tuple(idx[i] for i in S); cc=tuple(idx[i] for i in Sc)
                M[rpos[r]][cpos[cc]]+=val
            ranks[str(S)]=L.rank_Q(M)
        formula={str(S):rank_formula(n,k,S) for S in L.cut_list(3)}
        # note: L.flatten needs a single n for all legs; our indices are local to
        # each leg and have different dims.  We therefore cannot use it directly;
        # recompute the ranks from the explicit matrix with per-leg dims.
        rank_info["T_%d%s"%(n,str(tuple(k)))]={
            "n":n,"k":list(k),"leg_dims":dims,
            "ranks_exact":ranks,"rank_formula":formula,
            "ranks_match_formula":ranks==formula,
            "cut_required_profiles":{str(S):rank_formula(n,k,S) for S in L.cut_list(3)},
        }
        print("sector",n,k,"dims",dims,"ranks",ranks,"formula",formula,flush=True)
    out["partition_tensor_ranks"]=rank_info

    # Leg-dimension obstruction for GL-equivalence to a 7-dim-leg tensor:
    # binom(n,k)=7 only for (n,k)=(7,1),(7,6).
    out["GL_equivalence_obstruction"]={
        "claim":"no order-3 exterior power sector has all leg dimensions 7",
        "solutions_binom_eq_7":[[7,1],[7,6]],
        "sum_k_mod7_possible":sorted(set((a+b+c)%7 for a in (1,6) for b in (1,6) for c in (1,6))),
        "reason":"sum_i k_i = r*n must be divisible by n=7; sums of three values in {1,6} are 3,8,13,18, none divisible by 7"
    }

    # ---- Monte-Carlo dual bound
    rng=np.random.default_rng(20261221)
    J=300
    js=np.arange(1,J+1,dtype=np.float64)
    N=30000
    def sample_Z(nn):
        E=rng.exponential(size=(nn,J))
        S=np.sqrt(2.0*(E/(js[None,:]**2)).sum(axis=1))
        G=rng.normal(size=(nn,2))
        return S[:,None]*G
    Z=sample_Z(N)
    shapes={"equilateral":np.array([[0,0],[1,0],[0.5,math.sqrt(3)/2]],float),
            "collinear":np.array([[0,0],[0.5,0],[1,0]],float),
            "right":np.array([[0,0],[1,0],[0,1]],float)}
    def F_val(t,x,Z):
        vals=t[None,:]+Z@x.T
        return float(np.max(vals,axis=1).mean())
    def dual(n,k,x,Z):
        beta=np.array(k,float)/n
        best=1e9;bestt=None
        for s in range(4):
            t0=rng.normal(scale=0.3,size=3)
            res=minimize(lambda t:F_val(t,x,Z)-float(t@beta),t0,method='Nelder-Mead',
                         options={'xatol':1e-4,'fatol':1e-6,'maxiter':600})
            if res.fun<best: best=res.fun;bestt=res.x
        W=sum(np.linalg.norm(x[i]-x[j]) for i in range(3) for j in range(i+1,3))/2
        g=best
        log2phi=n*g/(W*math.log(2))
        return {"g_MC":g,"t":list(map(float,bestt)),"W":float(W),
                "log2_phi_upper_bound":float(log2phi),"phi_upper_bound":float(2**log2phi)}
    mc={}
    for n,k in sectors:
        for sname,x in shapes.items():
            mc["T_%d%s_%s"%(n,str(tuple(k)),sname)]=dual(n,k,x,Z)
            print("MC",n,k,sname,mc["T_%d%s_%s"%(n,str(tuple(k)),sname)]["phi_upper_bound"],flush=True)
    out["theorem_B1_dual_upper_bounds_MC_diagnostic"]=mc
    out["MC_note"]=("binary64 Monte-Carlo (N=%d, J=%d) diagnostic of the exact "
                    "inequality P_x(T_n(k)) <= n*inf_t[E max_i(t_i+x_i.Z)-t.k/n]; "
                    "not a certified interval; see README for the rigorous parts"% (N,J))
    with open(os.path.join(OUT,"exterior_probe.json"),"w") as f:
        json.dump(out,f,indent=1,default=str)
    print("elapsed",time.time()-t0)

if __name__=="__main__":
    main()
